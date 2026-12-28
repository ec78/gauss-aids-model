/*
** Expected-failure guard test (roadmap F8): quaidsCurvatureBootstrapFit() must reject an
** exogenous-mode aCtl (D-C2.3, design section 5; documented in
** docs/command-reference/quaidsCurvatureBootstrapFit.md).
*/

new;
library optmt;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidscurvature.src;
#include quaidsfixtures.src;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(200, 11, 0, 1);
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
bootOut = quaidsCurvatureBootstrapFit(w, intcpt, prices, totexp, instr, aCtl, 2, 1);
print "guard did not fire";
