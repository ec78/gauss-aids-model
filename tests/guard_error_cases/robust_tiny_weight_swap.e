/*
** Expected-failure guard test (stage D recheck, 0.8.0): quaidsRobustFit() must reject two tiny positive weights swapped: (100, 1e-9, 5e-9, ones) fitted, (100, 5e-9, 1e-9, ones) passed; each row is compared at 1e-10 times its own magnitude.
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
wt = 100|1e-9|5e-9|ones(rows(w)-3, 1);
wt2 = 100|5e-9|1e-9|ones(rows(w)-3, 1);
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl, wt);
rOut = quaidsRobustFit(qOut, w, prices, totexp, aCtl, weight=wt2);
print "guard did not fire";
