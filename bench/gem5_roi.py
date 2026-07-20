#!/usr/bin/env python3
"""Run and analyze the validated gem5 LAMMPS 500-atom ROI pair."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import shlex
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


ROI_RESET = 40
ROI_END = 60

STAT_NAMES = {
    "sim_insts": "simInsts",
    "cycles": "system.cpu.numCycles",
    "loads": "system.cpu.commitStats0.numLoadInsts",
    "stores": "system.cpu.commitStats0.numStoreInsts",
    "controls": "system.cpu.commitStats0.committedControl::IsControl",
    "l1d_misses": "system.cpu.dcache.demandMisses::total",
    "l1i_misses": "system.cpu.icache.demandMisses::total",
    "l2_misses": "system.l2.demandMisses::total",
    "sld_lookups": "system.cpu.sldLookups",
    "sld_candidates": "system.cpu.sldEliminationCandidates",
    "sld_eliminated": "system.cpu.sldEliminatedLoads",
    "sld_fallbacks": "system.cpu.sldConstableResourceFallbacks",
}


def die(message: str) -> None:
    raise ValueError(message)


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def active_tokens(path: Path) -> list[list[str]]:
    commands = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.split("#", 1)[0].strip()
        if line:
            commands.append(line.split())
    return commands


def validate_input(path: Path) -> dict[str, int]:
    run_steps = None
    roi_events: dict[str, int] = {}
    for tokens in active_tokens(path):
        if tokens[0] == "run" and len(tokens) >= 2:
            try:
                run_steps = int(tokens[1])
            except ValueError:
                die(f"{path}: run length must be an integer")
        if len(tokens) >= 4 and tokens[0] == "fix" and tokens[3] == "gem5/roi":
            args = tokens[4:]
            index = 0
            while index < len(args):
                keyword = args[index]
                if keyword in {"begin", "reset", "dump", "dumpreset", "end"}:
                    if index + 1 >= len(args):
                        die(f"{path}: missing timestep after {keyword}")
                    roi_events[keyword] = int(args[index + 1])
                    index += 2
                elif keyword in {"workid", "threadid"}:
                    index += 2
                else:
                    die(f"{path}: unsupported gem5/roi token {keyword!r}")

    if run_steps is None:
        die(f"{path}: no numeric run command found")
    if roi_events.get("reset") != ROI_RESET or roi_events.get("dump") != ROI_END:
        die(
            f"{path}: expected reset {ROI_RESET} and dump {ROI_END}, "
            f"found {roi_events}"
        )
    if run_steps <= ROI_END:
        die(
            f"{path}: run {run_steps} is unsafe because the final LAMMPS "
            f"step must be later than ROI end {ROI_END}; use run 61 or later"
        )
    return {"run_steps": run_steps, "roi_reset": ROI_RESET, "roi_end": ROI_END}


def read_cpu_config(path: Path) -> dict[str, str]:
    values: dict[str, str] = {}
    in_cpu = False
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if line.startswith("[") and line.endswith("]"):
            in_cpu = line == "[system.cpu]"
            continue
        if in_cpu and "=" in line:
            key, value = line.split("=", 1)
            values[key] = value
    return values


def parse_first_stats(path: Path) -> dict[str, int]:
    wanted = {value: key for key, value in STAT_NAMES.items()}
    values: dict[str, int] = {}
    inside = False
    found_section = False
    for line in path.read_text(encoding="utf-8").splitlines():
        if "Begin Simulation Statistics" in line:
            if found_section:
                break
            found_section = True
            inside = True
            continue
        if inside and "End Simulation Statistics" in line:
            break
        if not inside:
            continue
        fields = line.split()
        if len(fields) >= 2 and fields[0] in wanted:
            try:
                values[wanted[fields[0]]] = int(fields[1])
            except ValueError as error:
                die(f"{path}: non-integer value for {fields[0]}: {fields[1]}")

    if not found_section:
        die(f"{path}: no simulation statistics section found")
    missing = sorted(set(STAT_NAMES) - set(values))
    if missing:
        die(f"{path}: first statistics section is missing {', '.join(missing)}")
    return values


def parse_final_thermo(path: Path) -> tuple[int, tuple[float, ...]]:
    final: tuple[int, tuple[float, ...]] | None = None
    integer = re.compile(r"^[0-9]+$")
    for line in path.read_text(encoding="utf-8").splitlines():
        fields = line.split()
        if len(fields) != 6 or not integer.match(fields[0]):
            continue
        try:
            values = tuple(float(value) for value in fields[1:])
        except ValueError:
            continue
        candidate = (int(fields[0]), values)
        if final is None or candidate[0] > final[0]:
            final = candidate
    if final is None:
        die(f"{path}: no LAMMPS thermo row found")
    return final


def validate_result_dir(
    path: Path, role: str
) -> tuple[dict[str, int], tuple[int, tuple[float, ...]], dict[str, object]]:
    required = ["stats.txt", "config.ini", "lammps.stdout", "lammps.stderr"]
    missing = [name for name in required if not (path / name).is_file()]
    if missing:
        die(f"{path}: missing {', '.join(missing)}")
    if (path / "lammps.stderr").stat().st_size:
        die(f"{path}: lammps.stderr is not empty")

    thermo = parse_final_thermo(path / "lammps.stdout")
    if thermo[0] <= ROI_END:
        die(
            f"{path}: final timestep {thermo[0]} is not later than ROI end "
            f"{ROI_END}; this is final-step-contaminated data"
        )

    manifest: dict[str, object] = {}
    manifest_path = path / "roi_manifest.json"
    if manifest_path.is_file():
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        if int(manifest["run_steps"]) <= int(manifest["roi_end"]):
            die(f"{manifest_path}: unsafe run length recorded in manifest")
        if int(manifest.get("schema_version", 1)) >= 2 and not manifest.get(
            "fixed_guest_argv", False
        ):
            die(f"{manifest_path}: guest argv is not marked reproducible")

    cpu = read_cpu_config(path / "config.ini")
    expected = role == "sle"
    actual_sld = cpu.get("enableStableLoadDetector") == "true"
    actual_constable = (
        cpu.get("useConstableFUForStableLoadElimination") == "true"
    )
    if actual_sld != expected or actual_constable != expected:
        die(
            f"{path}: {role} CPU switch mismatch: "
            f"SLD={actual_sld}, Constable={actual_constable}"
        )
    return parse_first_stats(path / "stats.txt"), thermo, manifest


def ratio(numerator: int, denominator: int, scale: float = 1.0) -> float:
    if denominator == 0:
        return 0.0
    return scale * numerator / denominator


def extract_pair(baseline_dir: Path, sle_dir: Path, csv_path: Path) -> dict[str, object]:
    baseline, baseline_thermo, baseline_manifest = validate_result_dir(
        baseline_dir, "baseline"
    )
    sle, sle_thermo, sle_manifest = validate_result_dir(sle_dir, "sle")

    for key in ("sim_insts", "loads", "stores", "controls"):
        if baseline[key] != sle[key]:
            die(
                f"architectural mismatch for {key}: baseline={baseline[key]}, "
                f"SLE={sle[key]}"
            )
    if baseline_thermo != sle_thermo:
        die(
            "baseline and SLE final LAMMPS thermo rows differ: "
            f"{baseline_thermo} != {sle_thermo}"
        )
    for key in ("scale", "expected_atoms", "velocity_seed"):
        if baseline_manifest.get(key) != sle_manifest.get(key):
            die(
                f"manifest mismatch for {key}: "
                f"baseline={baseline_manifest.get(key)}, "
                f"SLE={sle_manifest.get(key)}"
            )
    for key in ("sld_lookups", "sld_candidates", "sld_eliminated", "sld_fallbacks"):
        if baseline[key] != 0:
            die(f"baseline {key} must be zero, found {baseline[key]}")

    row: dict[str, object] = {
        "baseline_dir": str(baseline_dir.resolve()),
        "sle_dir": str(sle_dir.resolve()),
        "roi_reset": ROI_RESET,
        "roi_end": ROI_END,
        "scale": baseline_manifest.get("scale", ""),
        "atoms": baseline_manifest.get("expected_atoms", ""),
        "velocity_seed": baseline_manifest.get("velocity_seed", 87287),
        "final_timestep": baseline_thermo[0],
        "sim_insts": baseline["sim_insts"],
        "loads": baseline["loads"],
        "stores": baseline["stores"],
        "controls": baseline["controls"],
        "baseline_cycles": baseline["cycles"],
        "sle_cycles": sle["cycles"],
        "baseline_ipc": ratio(baseline["sim_insts"], baseline["cycles"]),
        "sle_ipc": ratio(sle["sim_insts"], sle["cycles"]),
        "cycle_speedup_pct": 100.0 * (1.0 - sle["cycles"] / baseline["cycles"]),
        "baseline_l1d_misses": baseline["l1d_misses"],
        "sle_l1d_misses": sle["l1d_misses"],
        "baseline_l1d_mpki": ratio(baseline["l1d_misses"], baseline["sim_insts"], 1000.0),
        "sle_l1d_mpki": ratio(sle["l1d_misses"], sle["sim_insts"], 1000.0),
        "baseline_l1i_mpki": ratio(baseline["l1i_misses"], baseline["sim_insts"], 1000.0),
        "sle_l1i_mpki": ratio(sle["l1i_misses"], sle["sim_insts"], 1000.0),
        "baseline_l2_mpki": ratio(baseline["l2_misses"], baseline["sim_insts"], 1000.0),
        "sle_l2_mpki": ratio(sle["l2_misses"], sle["sim_insts"], 1000.0),
        "control_mpki": ratio(baseline["controls"], baseline["sim_insts"], 1000.0),
        "sld_lookups": sle["sld_lookups"],
        "sld_candidates": sle["sld_candidates"],
        "sld_eliminated": sle["sld_eliminated"],
        "sld_fallbacks": sle["sld_fallbacks"],
        "sld_eliminated_per_lookup_pct": ratio(sle["sld_eliminated"], sle["sld_lookups"], 100.0),
        "sld_eliminated_per_candidate_pct": ratio(sle["sld_eliminated"], sle["sld_candidates"], 100.0),
    }

    csv_path.parent.mkdir(parents=True, exist_ok=True)
    with csv_path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(row))
        writer.writeheader()
        writer.writerow(row)
    return row


def make_command(
    args: argparse.Namespace,
    role: str,
    cpu_type: str,
    output_dir: Path,
) -> list[str]:
    # Keep every guest-visible argument identical between roles and tags.
    # In particular, embedding output_dir in -log changes argument length and
    # can perturb the guest heap layout and cache mapping.
    guest_log = "/tmp/lammps-gem5-roi.log"
    scale = format(args.scale, ".12g")
    lammps_options = " ".join(
        [
            f"-var x {scale}",
            f"-var y {scale}",
            f"-var z {scale}",
            f"-in {shlex.quote(str(args.input.resolve()))}",
            f"-log {guest_log}",
        ]
    )
    return [
        str(args.gem5_bin),
        "-d",
        str(output_dir),
        str(args.gem5_config),
        "--num-cpus=1",
        "--caches",
        "--l2cache",
        "--strong-caches",
        "--mem-size=512MiB",
        "--cpu-clock=2GHz",
        "--sys-clock=1GHz",
        "--mem-type=DDR3_1600_8x8",
        f"--cpu-type={cpu_type}",
        "-c",
        str(args.lammps_bin),
        "-o",
        lammps_options,
        "--output",
        str(output_dir / "lammps.stdout"),
        "--errout",
        str(output_dir / "lammps.stderr"),
    ]


def run_one(
    args: argparse.Namespace,
    role: str,
    cpu_type: str,
    output_dir: Path,
    input_info: dict[str, int],
) -> None:
    output_dir.mkdir(parents=True)
    command = make_command(args, role, cpu_type, output_dir)
    manifest = {
        "schema_version": 2,
        "role": role,
        "cpu_type": cpu_type,
        "input": str(args.input.resolve()),
        "input_sha256": file_sha256(args.input),
        "fixed_guest_argv": True,
        **input_info,
        "command": command,
        "status": "running",
    }
    manifest_path = output_dir / "roi_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    started = time.perf_counter()
    with (output_dir / "gem5.console.log").open("w", encoding="utf-8") as console:
        completed = subprocess.run(
            command,
            cwd=args.input.parent,
            stdout=console,
            stderr=subprocess.STDOUT,
            check=False,
        )
    elapsed = time.perf_counter() - started
    (output_dir / "host_elapsed_seconds.txt").write_text(
        f"{elapsed:.6f}\n", encoding="utf-8"
    )
    manifest["status"] = "complete" if completed.returncode == 0 else "failed"
    manifest["returncode"] = completed.returncode
    manifest["host_elapsed_seconds"] = elapsed
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    if completed.returncode:
        die(
            f"{role} gem5 exited with {completed.returncode}; see "
            f"{output_dir / 'gem5.console.log'}"
        )
    redirected_log = output_dir / "fs/tmp/lammps-gem5-roi.log"
    if not redirected_log.is_file():
        die(f"{role} redirected LAMMPS log is missing: {redirected_log}")
    shutil.copy2(redirected_log, output_dir / "log.lammps")


def run_pair(args: argparse.Namespace) -> None:
    input_info = validate_input(args.input)
    cells = 20.0 * args.scale
    rounded_cells = round(cells)
    if args.scale <= 0 or abs(cells - rounded_cells) > 1e-9:
        die("--scale must be positive and produce an integer 20*scale")
    input_info.update(
        {
            "scale": args.scale,
            "expected_atoms": 4 * rounded_cells**3,
            "velocity_seed": 87287,
        }
    )
    for path in (args.gem5_bin, args.gem5_config, args.lammps_bin):
        if not path.exists():
            die(f"required path does not exist: {path}")

    group_dir = args.output_root / args.tag
    baseline_dir = group_dir / "baseline"
    sle_dir = group_dir / "sle"
    if group_dir.exists():
        die(f"output group already exists: {group_dir}")

    jobs = [
        ("baseline", "StrongMinorCPU", baseline_dir),
        ("sle", "StrongMinorSLECPU", sle_dir),
    ]
    print(
        f"validated input: {input_info['expected_atoms']} atoms, "
        f"run {input_info['run_steps']}, ROI {ROI_RESET}-{ROI_END}"
    )
    for role, cpu_type, output_dir in jobs:
        print(f"{role}: {shlex.join(make_command(args, role, cpu_type, output_dir))}")
    if args.dry_run:
        return

    if args.parallel:
        with ThreadPoolExecutor(max_workers=2) as pool:
            futures = [
                pool.submit(run_one, args, role, cpu, out, input_info)
                for role, cpu, out in jobs
            ]
            for future in futures:
                future.result()
    else:
        for role, cpu, output_dir in jobs:
            run_one(args, role, cpu, output_dir, input_info)

    csv_path = group_dir / "roi_summary.csv"
    row = extract_pair(baseline_dir, sle_dir, csv_path)
    print_summary(row, csv_path)


def print_summary(row: dict[str, object], csv_path: Path) -> None:
    print(f"CSV: {csv_path}")
    print(
        "ROI: insts={sim_insts}, baseline_cycles={baseline_cycles}, "
        "sle_cycles={sle_cycles}, speedup={cycle_speedup_pct:.6f}%, "
        "eliminated/lookups={sld_eliminated_per_lookup_pct:.6f}%".format(**row)
    )


def default_paths() -> dict[str, Path]:
    script = Path(__file__).resolve()
    workspace = script.parents[2]
    return {
        "workspace": workspace,
        "input": script.parent / "in.lj.gem5-roi",
        "gem5_bin": workspace / "build/X86/gem5.opt",
        "gem5_config": workspace / "gem5/configs/deprecated/example/se.py",
        "lammps_bin": workspace / "lammps/build-x86-roi/lmp_gem5-roi",
        "output_root": workspace / "outputs/lammps-roi-runs",
    }


def parse_args() -> argparse.Namespace:
    defaults = default_paths()
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="subcommand", required=True)

    run_parser = subparsers.add_parser("run", help="run baseline and SLE, then extract CSV")
    run_parser.add_argument("--tag", required=True, help="new output group name")
    run_parser.add_argument(
        "--scale",
        type=float,
        default=0.25,
        help="common LAMMPS x/y/z scale; 0.25 gives 500 atoms, 1 gives 32000",
    )
    run_parser.add_argument("--parallel", action="store_true", help="run both gem5 jobs concurrently")
    run_parser.add_argument("--dry-run", action="store_true", help="validate and print commands only")
    run_parser.add_argument("--input", type=Path, default=defaults["input"])
    run_parser.add_argument("--gem5-bin", type=Path, default=defaults["gem5_bin"])
    run_parser.add_argument("--gem5-config", type=Path, default=defaults["gem5_config"])
    run_parser.add_argument("--lammps-bin", type=Path, default=defaults["lammps_bin"])
    run_parser.add_argument("--output-root", type=Path, default=defaults["output_root"])

    extract_parser = subparsers.add_parser("extract", help="validate an existing pair and write CSV")
    extract_parser.add_argument("--baseline", type=Path, required=True)
    extract_parser.add_argument("--sle", type=Path, required=True)
    extract_parser.add_argument("--csv", type=Path, required=True)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    try:
        if args.subcommand == "run":
            run_pair(args)
        else:
            row = extract_pair(args.baseline, args.sle, args.csv)
            print_summary(row, args.csv)
    except (OSError, ValueError, json.JSONDecodeError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
