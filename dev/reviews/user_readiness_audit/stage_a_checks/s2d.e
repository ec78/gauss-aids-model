new;
library quaids;
#include ../../../../examples/example_data.src
{ w, intcpt, prices, totexp, instr } = quaidsExampleData(3000, 204);
print "S2d dims K N H: " cols(intcpt) cols(w) cols(instr);
aCtl = quaidsControlCreate(); aCtl.linear = 1; aCtl.maxiter = 1;
nm = 0 $+ "Z" $+ ftocv(seqa(1,1,cols(intcpt)+cols(w)+cols(instr)),1,0); aCtl.othnam = nm;
print "S2d assignment accepted";
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
print "S2d fit returned; wnam:";
print $qOut.wnam';
