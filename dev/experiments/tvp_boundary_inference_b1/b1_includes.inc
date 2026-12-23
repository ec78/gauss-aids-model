/*
** b1_includes.inc -- source chain shared by every B1 job (run from this
** directory). Phase C's conv_includes.inc list, plus Phase C's
** conv_lib.src (reused unchanged) and this study's b1_lib.src. Copied from
** Phase Q0's q0_includes.inc with q0_lib.src replaced by b1_lib.src.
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
#include b1_lib.src
