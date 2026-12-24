/*
** dc2_guard_check.e -- run prerequisite 5, seed-guard part (protocol
** section 11.3): a study-mode call with seed 1 must be refused before any
** data are generated or any file is written. Calls the harness entry
** _dc2RunCellSeeds(mode = 1 study, cell 101, r = 1, seed = 1) directly.
** Expected output: one "DC2 SEED GUARD: REFUSED" line and NOT the line
** "GUARD NOT TRIGGERED". run_dc2.ps1 -GuardCheck runs it and also checks
** that no output file was created.
**
** Run from this directory: tgauss -b -x dc2_guard_check.e
*/
new;
#include dc2_includes.inc

print "DC2 GUARD CHECK: calling the harness in study mode with seed 1 (cell 101, r 1)";
_dc2RunCellSeeds(1, 101, 1, 1);
print "GUARD NOT TRIGGERED";
