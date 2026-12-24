/*
** Expected-failure guard test (D-C2.3): quaidsExogeneityTest() must reject an exogenous-mode fit (no u row).
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidsrobust.src
#include ../src/quaidsendog.src
#include quaidsfixtures.src;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(200, 11, 0, 1);
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
{ st, pv, df } = quaidsExogeneityTest(qOut);
print "guard did not fire";
