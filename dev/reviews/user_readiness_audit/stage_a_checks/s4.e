new;
library pubtable, quaids;
#include pubtable_quaids.src
#include ../../../../examples/example_data.src
{ w, intcpt, prices, totexp, instr } = quaidsExampleData(3000, 204);
aCtl = quaidsControlCreate(); aCtl.linear = 1; aCtl.maxiter = 1;
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
coefTbl = ptFromQuaids(qOut);
call ptExport(coefTbl, "s4_results.md");
print "S4 ptExport returned";
