/* dc2_includes.inc -- include list of the D-C2.4 harness scripts (working
   directory dev/experiments/dc2_size_power_d4). Everything is #included
   from the repository at the run commit (protocol 11.2: no src/ change;
   the harness #includes src/ like the tests do); nothing is loaded from
   C:\gauss26\pkgs. The list is the one tests/quaids_exogenous_published_test.e
   uses, plus the E1 DGP catalogue. */
#include ../../../src/quaids.sdf;
#include ../../../src/quaidsutil.src;
#include ../../../src/quaidsiv.src;
#include ../../../src/quaidselas.src;
#include ../../../src/quaidsslutzky.src;
#include ../../../src/quaids.src;
#include ../../../src/quaidsrobust.src;
#include ../../../src/quaidsendog.src;
#include ../../../tests/quaidsdgp.src;
#include dc2_lib.src;
