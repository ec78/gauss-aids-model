/*
** Expected-failure guard test (stage D review, 0.8.0): quaidsFit() must reject a missing scalar intcpt (only a nonmissing scalar 0 means no shifters).
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include quaidsfixtures.src;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(300, 11, 1, 1);
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
qOut = quaidsFit(w, miss(0, 0), prices, totexp, instr, aCtl);
print "guard did not fire";
