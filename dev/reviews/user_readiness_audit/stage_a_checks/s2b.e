new;
library quaids;
#include ../../../../examples/example_data.src
{ w, intcpt, prices, totexp, instr } = quaidsExampleData(3000, 204);
print "S2b dims K N H: " cols(intcpt) cols(w) cols(instr);
aCtl = quaidsControlCreate(); aCtl.linear = 1; aCtl.maxiter = 1;
aCtl.othnam = 0 $+ ("Z1" $| "Food" $| "Housing" $| "Transportation" $| "Recreation" $| "Other" $| "Inst");
print "S2b assignment accepted";
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
print "S2b fit returned; wnam:";
print $qOut.wnam';
