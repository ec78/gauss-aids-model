/*
** Expected-failure guard test (D-C2.3): quaidsZeroFit() must reject exogenous-expenditure mode (0.7.0 scope,
** design section 5).
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidszerocorrect.src
#include quaidsfixtures.src;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(200, 11, 0, 1);
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
zOut = quaidsZeroFit(w, intcpt, prices, totexp, instr, aCtl);
print "guard did not fire";
