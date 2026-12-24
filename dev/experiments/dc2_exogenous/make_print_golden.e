/*
** make_print_golden.e -- writes the D-C2.3 G0 print golden: IV-mode
** printQuaids() output for five fits (tests/quaidsg0print.src). Run ONCE
** from the tests/ directory of a checkout of commit adce0bd (before the
** D-C2.3 core edit), with tests/quaidsg0print.src copied in:
**   cd tests ; tgauss -b -x ../dev/experiments/dc2_exogenous/make_print_golden.e
** Writes fixtures/g0/g0_print_golden.txt.
*/
new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src
#include quaidsfixtures.src
#include quaidsg0print.src

output file = fixtures/g0/g0_print_golden.txt reset;
screen off;
_quaidsG0PrintAll();
screen on;
output off;
print "print golden written";
