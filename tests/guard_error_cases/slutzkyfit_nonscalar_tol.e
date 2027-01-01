/*
** Expected-failure guard test (stage C review): quaidsSlutzkyFit() must reject a nonscalar tolerance.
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
#include ../src/quaidsendog.src
#include ../src/quaidsformula.src
#include ../src/quaidspost.src
#include ../src/quaidsslutzkyfit.src
#include ../src/quaidsdata.src
#include quaidsfixtures.src;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(200, 11, 0, 1);
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
{ ip, pp, tp0 } = quaidsEvalPoint(qOut, prices, totexp);
sOut = quaidsSlutzkyFit(qOut.bestB, qOut.bestV, ip, pp, tp0, aCtl, tol=1e-8|1e-8);
print "guard did not fire";
