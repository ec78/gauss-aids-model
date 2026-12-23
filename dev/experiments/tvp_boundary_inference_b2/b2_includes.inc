/*
** b2_includes.inc -- source chain shared by every B2 job (run from this
** directory). Copied from Phase B1's b1_includes.inc with b1_lib.src
** replaced by this study's b2_lib.src. Phase C's conv_lib.src is reused
** unchanged (hash checked against Phase C's FREEZE.sha256 by run_b2.ps1).
*/
#include ../../../src/quaids.sdf
#include ../../../src/quaidsutil.src
#include ../../../src/quaidsiv.src
#include ../../../src/quaidselas.src
#include ../../../src/quaidsslutzky.src
#include ../../../src/quaids.src
#include ../../../src/quaidstvp.src
#include ../../../src/quaidstvpkalman.src
#include ../../../src/quaidstvpmle.src
#include ../../../src/quaidstvpsmooth.src
#include ../../../src/quaidstvpelas.src
#include ../../../src/quaidstvpfit.src
#include ../../../tests/quaidsfixtures.src
#include ../../../examples/example_data.src
#include ../tvp_conv_study/conv_lib.src
#include b2_lib.src
