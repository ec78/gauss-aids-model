new;
library quaids;
#include ../../../../examples/example_data.src
{ w, intcpt, prices, totexp, instr } = quaidsExampleData(3000, 204);
print "S2c dims K N H: " cols(intcpt) cols(w) cols(instr);
aCtl = quaidsControlCreate(); aCtl.linear = 1; aCtl.maxiter = 1;
aCtl.othnam = "Food";
print "S2c assignment accepted";
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
print "S2c fit returned; wnam:";
print $qOut.wnam';
