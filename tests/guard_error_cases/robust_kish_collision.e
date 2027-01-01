/*
** Expected-failure guard test (stage D review, 0.8.0): quaidsRobustFit() must reject a different weight with the same Kish effective n: (1,4,4) and (2,2,5) repeated have equal sum and sum of squares.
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
wt = reshape(1|4|4, rows(w), 1);
wt2 = reshape(2|2|5, rows(w), 1);
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl, wt);
rOut = quaidsRobustFit(qOut, w, prices, totexp, aCtl, weight=wt2);
print "guard did not fire";
