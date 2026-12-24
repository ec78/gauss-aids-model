/*
** make_g0_golden.e -- writes the D-C2.3 G0 golden dump of the IV path.
** Run ONCE from the tests/ directory on the code BEFORE the D-C2.3 core
** edit (commit adce0bd):
**   cd tests ; tgauss -b -x ../dev/experiments/dc2_exogenous/make_g0_golden.e
** Writes tests/fixtures/g0/g0_iv_golden.fmt (binary, exact) and prints
** every value at %.17g to the console. That console log (5.4 MB,
** g0_golden_dump.txt) is not committed; its sha256 is recorded in
** dev/experiments/dc2_exogenous/README.md.
*/
new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src
#include quaidsfixtures.src
#include quaidsg0.src

g0 = _quaidsG0Run();
save fixtures/g0/g0_iv_golden = g0;
print "G0 golden rows: " rows(g0);
i = 1;
do while i <= rows(g0);
    print sprintf("%.17g", g0[i]);
    i = i + 1;
endo;
