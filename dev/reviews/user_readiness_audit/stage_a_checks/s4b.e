new;
library pubtable, quaids;
#include quaids.sdf
#include pubtable_quaids.src
#include ../../../../examples/example_data.src
{ w, intcpt, prices, totexp, instr } = quaidsExampleData(3000, 204);
aCtl = quaidsControlCreate(); aCtl.linear = 1; aCtl.maxiter = 1;
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
coefTbl = ptFromQuaids(qOut);
call ptExport(coefTbl, "s4b_results.md");
print "S4b ptExport returned";
mdl = ptModelFromQuaids("Good 1", qOut, 1);
print "S4b ptModelFromQuaids returned";
