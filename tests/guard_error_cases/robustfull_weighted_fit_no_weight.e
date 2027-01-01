/*
** Expected-failure guard test (stage D review, 0.8.0): quaidsRobustFullFit() forwards its default weight = 0, so on a weighted fit without weight= it stops with the quaidsRobustFit message.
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
#include ../src/quaidswelfare.src
#include ../src/quaidsrobust.src
#include ../src/quaidsendog.src
#include ../src/quaidsdiagnostics.src
#include ../src/quaidsstability.src
#include ../src/quaidsworkflow.src
#include ../src/quaidssurvey.src
#include ../src/quaidsreplicate.src
#include ../src/quaidsscenario.src
#include ../src/quaidspost.src
#include quaidsfixtures.src;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(300, 11, 1, 1);
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
rndseed 7;
wt = .5 + rndu(rows(w), 1);
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl, wt);
rfOut = quaidsRobustFullFit(qOut, w, prices, totexp, aCtl);
print "guard did not fire";
