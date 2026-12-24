/* a2_includes.inc -- include list of the A2 harness jobs (working directory
   dev/experiments/a2_covariance). Everything is #included from
   the repository; nothing is loaded from C:\gauss26\pkgs (protocol 10.4).
   tests/quaidsdgp.src is E1's catalogue (PR #21, master 55dd33e);
   quaidsdirectcov.src is P2's sandwich covariance (PR #30, master a0a2797),
   which needs quaidsrobust.src for its H1 comparator (SWAP_IN.md). */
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
#include ../../../src/quaidsrobust.src;
#include ../../prototypes/aids_direct_lm/quaidsdirectcov.src;
#include a2_interfaces.src;
#include a2_lib.src;
