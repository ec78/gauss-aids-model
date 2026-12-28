/*
** Expected-failure guard test: quaidsFull() with scalar instrVars = 0 in
** the default IV mode must still stop with quaidsFit()'s instr = 0 error
** (no instruments is allowed only in exogenous mode). Checks that the
** quaidsFull() selector fix (one named instrument) did not change this.
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidsformula.src;
#include quaidsfixtures.src;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(200, 11, 0, 1);
dat = w~prices~totexp~instr~intcpt;
nm = "w1" $| "w2" $| "w3" $| "w4" $| "w5" $| "p1" $| "p2" $| "p3" $| "p4" $| "p5" $| "lx" $| "WageIncome" $| "s1";
df_ = asDF(dat, nm);
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
qOut = quaidsFull(df_, "w1" $| "w2" $| "w3" $| "w4" $| "w5", "p1" $| "p2" $| "p3" $| "p4" $| "p5", "lx", 0, "s1", aCtl);
print "guard did not fire";
