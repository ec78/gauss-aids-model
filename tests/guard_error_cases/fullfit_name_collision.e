/*
** Expected-failure guard test (stage E review, 0.8.0): quaidsFullFit() names the goods after their share columns, so share column names that are identical in their first 8 characters (food_exp1, food_exp2, ...) must stop with the 8-character uniqueness message. The deprecated quaidsFull() names goods W1..Wn and accepts them; the workaround is quaidsFullData() plus quaidsFit() (see quaidsFullFit.md).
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
n = cols(w);
sv = "food_exp1" $| "food_exp2" $| "food_exp3" $| "food_exp4" $| "food_exp5";
pv = "p1" $| "p2" $| "p3" $| "p4" $| "p5";
data = asDF(w[., 1], sv[1]);
i = 2;
do while i <= n;
    data = dfaddcol(data, sv[i], w[., i]);
    i = i + 1;
endo;
i = 1;
do while i <= n;
    data = dfaddcol(data, pv[i], prices[., i]);
    i = i + 1;
endo;
data = dfaddcol(data, "lnx", totexp);
data = dfaddcol(data, "lninc", instr);
data = dfaddcol(data, "age", intcpt);
aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids");
qOut = quaidsFullFit(data, sv[1:n], "age", pv[1:n], "lnx", "lninc", aCtl);
print "guard did not fire";
