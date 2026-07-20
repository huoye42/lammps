/* -*- c++ -*- ----------------------------------------------------------
   LAMMPS - Large-scale Atomic/Molecular Massively Parallel Simulator
   https://www.lammps.org/, Sandia National Laboratories

   This optional fix emits gem5 m5ops at exact LAMMPS timestep boundaries.
------------------------------------------------------------------------- */

#ifdef FIX_CLASS
// clang-format off
#ifdef LMP_GEM5_ROI
FixStyle(gem5/roi,FixGem5ROI);
#endif
// clang-format on
#else

#ifndef LMP_FIX_GEM5_ROI_H
#define LMP_FIX_GEM5_ROI_H

#ifdef LMP_GEM5_ROI

#include "fix.h"

namespace LAMMPS_NS {

class FixGem5ROI : public Fix {
 public:
  FixGem5ROI(class LAMMPS *, int, char **);

  int setmask() override;
  void setup(int) override;
  void end_of_step() override;

 private:
  bigint begin_step;
  bigint reset_step;
  bigint dump_step;
  bigint dump_reset_step;
  bigint end_step;
  uint64_t work_id;
  uint64_t thread_id;

  bool begin_fired;
  bool reset_fired;
  bool dump_fired;
  bool dump_reset_fired;
  bool end_fired;

  void emit_events();
};

}    // namespace LAMMPS_NS

#endif    // LMP_GEM5_ROI
#endif    // LMP_FIX_GEM5_ROI_H
#endif    // FIX_CLASS
