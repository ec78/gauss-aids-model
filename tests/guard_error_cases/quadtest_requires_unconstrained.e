/*
** Expected-failure guard test (stage D, 0.8.0): quaidsQuadraticTest() must reject a homogeneity-imposed fit and name the setter (was print+stop).
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidstests.src
#include quaidsfixtures.src;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(300, 11, 1, 1);
aCtl = quaidsControlCreate();
aCtl.linear = 0;
aCtl.maxiter = 100;
aCtl = quaidsSetHomogeneity(aCtl, 1);
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
{ s, p, d } = quaidsQuadraticTest(qOut);
print "guard did not fire";
