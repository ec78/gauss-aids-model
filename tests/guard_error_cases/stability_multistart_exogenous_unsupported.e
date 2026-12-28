/*
** Expected-failure guard test (roadmap F8): quaidsStabilityMultiStart() must reject an
** exogenous-mode aCtl (D-C2.3, design section 5; the frozen D5 evidence is for the IV fit only;
** documented in docs/command-reference/quaidsStabilityMultiStart.md).
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidsstability.src;
#include quaidsfixtures.src;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(200, 11, 0, 1);
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
ms = quaidsStabilityMultiStart(w, intcpt, prices, totexp, instr, aCtl);
print "guard did not fire";
