new;
library quaids;
#include ../../../../examples/example_data.src
{ wFull, intcpt, pricesFull, totexp, instr } = quaidsExampleData(500, 204);
nSub = 3; wRaw = wFull[., 1:nSub]; w = wRaw ./ sumc(wRaw'); prices = pricesFull[., 1:nSub];
aCtl = quaidsControlCreate(); aCtl.linear = 1; aCtl.homogenous = 1;
qM = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
print "S7 master settings (linear=1, maxiter default 50): model=" $+ qM.model;
print "S7 iterations=" qM.iterations " converged=" qM.converged;
aCtl.maxiter = 1;
qB = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
print "S7 branch settings (linear=1, maxiter=1): model=" $+ qB.model;
print "S7 iterations=" qB.iterations " converged=" qB.converged;
print "S7 max abs diff homogSse[1:2] master vs branch:" maxc(abs(qM.homogSse[1:2]-qB.homogSse[1:2]));
