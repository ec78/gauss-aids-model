/*
** Expected-failure guard test (stage D, 0.8.0): quaidsRobustFit() must reject a sample with a different number of rows from the fit (U8).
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

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(300, 11, 1, 1);
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
r = rows(w) - 10;
rOut = quaidsRobustFit(qOut, w[1:r, .], prices[1:r, .], totexp[1:r], aCtl);
print "guard did not fire";
