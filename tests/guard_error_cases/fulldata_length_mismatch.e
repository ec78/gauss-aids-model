/*
** Expected-failure guard test (stage C): quaidsFullData() must reject share and price lists of different lengths.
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
#include ../src/quaidsformula.src
#include ../src/quaidspost.src
#include ../src/quaidsslutzkyfit.src
#include ../src/quaidsdata.src
#include quaidsfixtures.src;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(200, 11, 0, 1);
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
data = asDF(w[., 1], "W1");
data = dfaddcol(data, "P1", prices[., 1]);
data = dfaddcol(data, "P2", prices[., 2]);
data = dfaddcol(data, "X", totexp);
fd = quaidsFullData(data, "W1", "P1" $| "P2", "X", 0, 0);
print "guard did not fire";
