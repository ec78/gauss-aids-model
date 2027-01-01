/*
** Expected-failure guard test (stage D, 0.8.0): quaidsHomogeneityTest() must reject a homogeneity-imposed fit and name the setter (was print+stop recommending aCtl.homogenous).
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
aCtl.linear = 1;
aCtl.maxiter = 1;
aCtl = quaidsSetHomogeneity(aCtl, 1);
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
{ s, p, d } = quaidsHomogeneityTest(qOut);
print "guard did not fire";
