new;
library quaids;
#include ../../../../examples/example_data.src
{ w, intcpt, prices, totexp, instr } = quaidsExampleData(3000, 204);
aCtl = quaidsControlCreate(); aCtl.linear = 1; aCtl.maxiter = 1;
print "S9 calling quaidsFit with rows(totexp) = rows(w) - 10";
qOut = quaidsFit(w, intcpt, prices, totexp[1:rows(w)-10], instr, aCtl);
print "S9 quaidsFit returned without error; model=" $+ qOut.model;
