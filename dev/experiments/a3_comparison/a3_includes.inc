/* a3_includes.inc -- include list of the A3 comparison jobs (working
   directory dev/experiments/a3_comparison). Everything is #included from
   the repository at the A3 base commit; nothing is loaded with `library`
   and nothing is read from C:\gauss26\pkgs. Every included file is only
   read: A3 edits no file outside this directory. */
#include ../../../src/quaids.sdf;
#include ../../../src/quaidsutil.src;
#include ../../../src/quaidsiv.src;
#include ../../../src/quaidselas.src;
#include ../../../src/quaidsslutzky.src;
#include ../../../src/quaids.src;
#include ../../../tests/quaidsdgp.src;
#include ../../prototypes/aids_direct_lm/quaidsdirect.src;
#include ../../prototypes/aids_direct_lm/quaidsdirectsym.src;
#include ../../prototypes/aids_direct_lm/quaidsdirectmvp.src;
#include a3_lib.src;
