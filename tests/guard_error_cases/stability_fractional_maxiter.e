/*
** Expected-failure guard test: quaidsStabilityMultiStart() must reject a
** non-integer aCtl.maxiter before any fit runs.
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

aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 50.5;
aCtl.homogenous = 1;

{ w, intcpt, prices, totexp, instr, trueParams } = _quaidsSyntheticDGP(1000, 204, 0, 1);
ms = quaidsStabilityMultiStart(w, intcpt, prices, totexp, instr, aCtl);
print "guard did not fire";
