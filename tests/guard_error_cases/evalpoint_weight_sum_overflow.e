/*
** Expected-failure guard test (stage C review): quaidsEvalPoint() must reject weights whose finite values sum to infinity.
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
wt = 1e308*ones(rows(w), 1);
{ ip, pp, tp0 } = quaidsEvalPoint(qOut, prices, totexp, weight=wt);
print "guard did not fire";
