/*
** Expected-failure guard test (stage D, 0.8.0): quaidsRobustFit() must reject a weighted qOut when no weight is passed (U8; it used to return an unweighted sandwich silently).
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

rndseed 7;
{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(300, 11, 1, 1);
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
wt = .5 + rndu(rows(w), 1);
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl, wt);
rOut = quaidsRobustFit(qOut, w, prices, totexp, aCtl);
print "guard did not fire";
