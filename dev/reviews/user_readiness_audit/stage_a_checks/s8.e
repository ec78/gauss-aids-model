new;
library quaids;
#include ../../../../examples/example_data.src
{ w, intcpt, prices, totexp, instr } = quaidsExampleData(3000, 204);
nobs = rows(w);
weight = 0.2 + 3*rndu(nobs,1);
aCtl = quaidsControlCreate(); aCtl.linear = 1; aCtl.maxiter = 1;
qW = quaidsFit(w, intcpt, prices, totexp, instr, aCtl, weight);
print "S8 qW.weighted=" qW.weighted;
r1 = quaidsRobustFit(qW, w, prices, totexp, aCtl, weight=weight);
print "S8 weighted robust call returned";
r0 = quaidsRobustFit(qW, w, prices, totexp, aCtl);
print "S8 unweighted robust call on weighted fit returned (no message above means none was printed)";
s1 = sqrt(diag(r1.v)); s0 = sqrt(diag(r0.v));
print "S8 max abs rel diff in robust SEs:" maxc(abs(s0./s1 - 1));
print "S8 first 5 SEs weighted / unweighted:";
print s1[1:5]' ;
print s0[1:5]' ;
