# gem5 ROI markers for LAMMPS

The optional `fix gem5/roi` style emits X86 gem5 m5ops at exact LAMMPS
timestep boundaries. It is disabled in normal LAMMPS builds and currently
supports a single MPI rank.

## Build

First build gem5's X86 m5ops library:

```sh
cd /path/to/gem5/util/m5
scons build/x86/out/libm5.a -j8
```

Configure a separate LAMMPS build with `ENABLE_GEM5_ROI=ON`, supplying the
gem5 source directory and the resulting `libm5.a`. The build used for this
experiment is `build-x86-roi/lmp_gem5-roi`; the normal `build-x86/lmp` is not
modified.

## Syntax

```text
fix ID group-ID gem5/roi keyword timestep ...
```

Supported event keywords are:

- `begin`: call `m5_work_begin()`.
- `reset`: call `m5_reset_stats()`.
- `dump`: call `m5_dump_stats()`.
- `dumpreset`: call `m5_dump_reset_stats()` to close one interval and begin
  the next at the same timestep.
- `end`: call `m5_work_end()`.
- `workid` and `threadid`: optional IDs passed to work-begin/end operations.

For the 500-atom validation:

```text
fix gem5roi all gem5/roi begin 20 reset 40 dump 60 end 60
```

This warms through timestep 40 and produces a measurement statistics section
for timestep 40 through 60. The earlier `begin` marker is retained as a
work-item annotation; `reset 40` is the boundary that starts measurement.
The production input runs through timestep 61. This single post-ROI guard step
keeps timestep 60 from becoming LAMMPS's final step; using `run 60` pulls
final-step work into the measured interval and is not equivalent to the
validated window. The guard step still avoids almost all of the unmeasured
60--100 tail used during the initial validation.
The m5ops-enabled binary must only execute an input containing this fix inside
gem5; X86 magic instructions are not valid during native host execution.

For five consecutive 20-timestep reference windows, use `reset 0`, followed
by `dumpreset` events at timestep 20, 40, 60, 80, and 100.

## Automated production runs

`gem5_roi.py` validates the ROI boundary, runs the baseline and SLE CPUs, and
writes a one-row CSV from the first gem5 statistics section. A production run
must finish later than timestep 60; the tool rejects final-step-contaminated
`run 60` inputs and results.

Validate and print the commands without running gem5:

```sh
./gem5_roi.py run --tag lj-500-check --dry-run --parallel
```

Run both configurations concurrently:

```sh
./gem5_roi.py run --tag lj-500-production --parallel
```

Run the default full spatial scale (32,000 atoms):

```sh
./gem5_roi.py run \
  --tag lj-32000-seed87287-roi40-60-v1 \
  --scale 1 \
  --parallel
```

The runner records `scale`, expected atom count, and velocity seed in both
manifests and in the generated CSV. `--scale 0.25` gives 500 atoms, while
`--scale 1` gives the default 32,000 atoms.

Revalidate and extract an existing pair:

```sh
./gem5_roi.py extract \
  --baseline /path/to/baseline \
  --sle /path/to/sle \
  --csv /path/to/roi_summary.csv
```

The runner refuses to reuse an existing output group. Each generated result
contains `roi_manifest.json`, `host_elapsed_seconds.txt`, and the gem5 console
log in addition to the normal gem5 and LAMMPS outputs.

The guest-visible command line is independent of the tag and output directory.
Both CPU roles use the same absolute input path and the fixed guest log path
`/tmp/lammps-gem5-roi.log`; gem5 redirects that path per output directory and
the runner copies it to `log.lammps` after a successful run. This prevents
output-path length from perturbing the guest heap layout and cache mapping.
