/*
** Expected-failure guard test (stage E, 0.8.0): quaidsFit() must refuse control good names whose count is not the number of share columns.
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
#include ../src/quaidspost.src
#include quaidsfixtures.src;
{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(300, 11, 0, 1);
aCtl = quaidsSetControlNames(quaidsSetModel(quaidsControlCreate(), "la-aids"), "Food" $| "Housing" $| "Other");
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
print "guard did not fire";
