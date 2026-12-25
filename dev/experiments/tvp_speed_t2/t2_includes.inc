/*
** t2_includes.inc -- source chain shared by every T2 job (run from this
** directory). The Phase C / S0 chain: the TVP sources and the src/ files
** quaidsFit() needs (anchor H), tests/quaidsfixtures.src (DGP),
** examples/example_data.src (anchor data), ../tvp_conv_study/conv_lib.src
** (frozen DGP state0, true Q/H, static H rule, independent fixed-Q LL),
** ../tvp_speed_study/s0_lib.src (_s0Zarr, _s0Eval, _s0CountQUpdate; F4
** reuse) and this stage's t2_lib.src. Every included file except
** t2_lib.src is in the freeze manifest.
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
#include ../tvp_speed_study/s0_lib.src
#include t2_lib.src
