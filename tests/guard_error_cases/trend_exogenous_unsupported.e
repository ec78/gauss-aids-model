/*
** Expected-failure guard test (D-C2.3): quaidsTrendFit() must reject exogenous-expenditure mode (0.7.0 scope,
** design section 5).
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidstrend.src
#include quaidsfixtures.src;

{ w, intcpt, prices, totexp, instr } = _quaidsTrendSyntheticDGP(400, 12345, 0);
aCtl = quaidsControlCreate();
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
tOut = quaidsTrendFit(w, intcpt, prices, totexp, instr, aCtl);
print "guard did not fire";
