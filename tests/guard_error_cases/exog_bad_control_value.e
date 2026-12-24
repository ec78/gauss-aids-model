/*
** Expected-failure guard test (D-C2.3): quaidsFit() must reject aCtl.exogenous set directly to anything but 0 or 1.
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include quaidsfixtures.src;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(200, 11, 0, 1);
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
aCtl.exogenous = 2;
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
print "guard did not fire";
