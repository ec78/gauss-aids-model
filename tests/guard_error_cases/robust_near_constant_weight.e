/*
** Expected-failure guard test (stage D review, 0.8.0): quaidsRobustFit() must reject a near-constant, non-constant weight (1 +/- 5e-6) on an unweighted fit; its Kish n is within 3e-11 of nobs.
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidsrobust.src
#include quaidsfixtures.src;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(300, 11, 1, 1);
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
wt = 1 + 5e-6*reshape(1|-1, rows(w), 1);
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
rOut = quaidsRobustFit(qOut, w, prices, totexp, aCtl, weight=wt);
print "guard did not fire";
