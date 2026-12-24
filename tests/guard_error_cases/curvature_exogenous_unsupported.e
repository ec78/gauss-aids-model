/*
** Expected-failure guard test (D-C2.3): quaidsCurvatureFit() must reject an exogenous-mode fit (it profiles
** the u coefficient; design section 5).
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
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
cOut = quaidsCurvatureFit(qOut, w, prices, totexp, aCtl);
print "guard did not fire";
