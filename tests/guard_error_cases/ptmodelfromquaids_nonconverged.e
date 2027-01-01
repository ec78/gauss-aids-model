/*
** Expected-failure guard test (stage D, 0.8.0): ptModelFromQuaids() must refuse a fit that did not converge (needs pubtable).
*/

new;
library pubtable;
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
#include ../src/quaidsreplicate.src
#include ../src/quaidsscenario.src
#include ../src/quaidspost.src
#include ../src/pubtable_quaids.src;
#include quaidsfixtures.src;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(200, 11, 1, 1);
aCtl = quaidsControlCreate();
aCtl.linear = 0;
aCtl.maxiter = 2;
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
print "converged:" qOut.converged;
mdl = ptModelFromQuaids("g1", qOut, 1);
print "guard did not fire";
