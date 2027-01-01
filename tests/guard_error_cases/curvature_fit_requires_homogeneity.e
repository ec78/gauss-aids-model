/*
** Expected-failure guard test (stage D, 0.8.0): quaidsCurvatureFit() must reject an unconstrained fit and name the setter.
*/

new;
library optmt;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidscurvature.src;
#include quaidsfixtures.src;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(300, 11, 1, 1);
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
aCtl = quaidsSetHomogeneity(aCtl, 0);
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
cOut = quaidsCurvatureFit(qOut, w, prices, totexp, aCtl);
print "guard did not fire";
