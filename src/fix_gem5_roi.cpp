/* ----------------------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories

   This optional fix emits gem5 m5ops at exact LAMMPS timestep boundaries.
------------------------------------------------------------------------- */

#ifdef LMP_GEM5_ROI

#include "fix_gem5_roi.h"

#include "comm.h"
#include "error.h"
#include "update.h"
#include "utils.h"

#include <gem5/m5ops.h>

#include <cstring>

using namespace LAMMPS_NS;
using namespace FixConst;

namespace {

constexpr bigint disabled_step = -1;

}    // namespace

/* ---------------------------------------------------------------------- */

FixGem5ROI::FixGem5ROI(LAMMPS *lmp, int narg, char **arg) :
    Fix(lmp, narg, arg), begin_step(disabled_step), reset_step(disabled_step),
    dump_step(disabled_step), dump_reset_step(disabled_step), end_step(disabled_step), work_id(0),
    thread_id(0), begin_fired(false), reset_fired(false), dump_fired(false),
    dump_reset_fired(false), end_fired(false)
{
  if (narg < 5 || ((narg - 3) % 2) != 0) error->all(FLERR, "Illegal fix gem5/roi command");

  bool begin_seen = false;
  bool reset_seen = false;
  bool dump_seen = false;
  bool dump_reset_seen = false;
  bool end_seen = false;
  bool workid_seen = false;
  bool threadid_seen = false;

  for (int iarg = 3; iarg < narg; iarg += 2) {
    const bigint value = utils::bnumeric(FLERR, arg[iarg + 1], false, lmp);
    if (value < 0) error->all(FLERR, "Fix gem5/roi values must be non-negative");

    if (strcmp(arg[iarg], "begin") == 0) {
      if (begin_seen) error->all(FLERR, "Duplicate fix gem5/roi begin keyword");
      begin_step = value;
      begin_seen = true;
    } else if (strcmp(arg[iarg], "reset") == 0) {
      if (reset_seen) error->all(FLERR, "Duplicate fix gem5/roi reset keyword");
      reset_step = value;
      reset_seen = true;
    } else if (strcmp(arg[iarg], "dump") == 0) {
      if (dump_seen) error->all(FLERR, "Duplicate fix gem5/roi dump keyword");
      dump_step = value;
      dump_seen = true;
    } else if (strcmp(arg[iarg], "dumpreset") == 0) {
      if (dump_reset_seen) error->all(FLERR, "Duplicate fix gem5/roi dumpreset keyword");
      dump_reset_step = value;
      dump_reset_seen = true;
    } else if (strcmp(arg[iarg], "end") == 0) {
      if (end_seen) error->all(FLERR, "Duplicate fix gem5/roi end keyword");
      end_step = value;
      end_seen = true;
    } else if (strcmp(arg[iarg], "workid") == 0) {
      if (workid_seen) error->all(FLERR, "Duplicate fix gem5/roi workid keyword");
      work_id = static_cast<uint64_t>(value);
      workid_seen = true;
    } else if (strcmp(arg[iarg], "threadid") == 0) {
      if (threadid_seen) error->all(FLERR, "Duplicate fix gem5/roi threadid keyword");
      thread_id = static_cast<uint64_t>(value);
      threadid_seen = true;
    } else {
      error->all(FLERR, "Unknown fix gem5/roi keyword {}", arg[iarg]);
    }
  }

  if (!(begin_seen || reset_seen || dump_seen || dump_reset_seen || end_seen))
    error->all(FLERR, "Fix gem5/roi requires at least one event keyword");

  if (comm->nprocs != 1) error->all(FLERR, "Fix gem5/roi currently requires exactly one MPI rank");
}

/* ---------------------------------------------------------------------- */

int FixGem5ROI::setmask()
{
  int mask = 0;
  mask |= END_OF_STEP;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixGem5ROI::setup(int /* vflag */)
{
  emit_events();
}

/* ---------------------------------------------------------------------- */

void FixGem5ROI::end_of_step()
{
  emit_events();
}

/* ---------------------------------------------------------------------- */

void FixGem5ROI::emit_events()
{
  const bigint step = update->ntimestep;

  if (!begin_fired && step == begin_step) {
    begin_fired = true;
    utils::logmesg(lmp, "gem5/roi: work begin at timestep {}\n", step);
    m5_work_begin(work_id, thread_id);
  }

  if (!reset_fired && step == reset_step) {
    reset_fired = true;
    utils::logmesg(lmp, "gem5/roi: reset stats at timestep {}\n", step);
    m5_reset_stats(0, 0);
  }

  if (!dump_fired && step == dump_step) {
    dump_fired = true;
    m5_dump_stats(0, 0);
    utils::logmesg(lmp, "gem5/roi: dump stats at timestep {}\n", step);
  }

  if (!dump_reset_fired && step == dump_reset_step) {
    dump_reset_fired = true;
    m5_dump_reset_stats(0, 0);
    utils::logmesg(lmp, "gem5/roi: dump and reset stats at timestep {}\n", step);
  }

  if (!end_fired && step == end_step) {
    end_fired = true;
    utils::logmesg(lmp, "gem5/roi: work end at timestep {}\n", step);
    m5_work_end(work_id, thread_id);
  }
}

#endif    // LMP_GEM5_ROI
