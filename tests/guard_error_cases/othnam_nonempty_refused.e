/*
** Expected-failure guard test (stage E, 0.8.0): a non-empty aCtl.othnam (deprecated string field, which failed with a GAUSS index error before 0.8.0) must be refused with a message naming quaidsSetControlNames().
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
{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(300, 11, 0, 1);
aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids");
aCtl.othnam = "Food";
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
print "guard did not fire";
