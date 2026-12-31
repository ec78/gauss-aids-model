new;
#include quaids.sdf
library pubtable, quaids;
#include pubtable_quaids.src
#include ../../../../examples/example_data.src
{ w, intcpt, prices, totexp, instr } = quaidsExampleData(3000, 204);
aCtl2 = quaidsControlCreate(); aCtl2.linear = 1; aCtl2.maxiter = 1;
qIv = quaidsFit(w, intcpt, prices, totexp, instr, aCtl2);
print "S5b IV rows(bestB)=" rows(qIv.bestB) " rows(unam)=" rows(qIv.unam);
call ptExport(ptFromQuaids(qIv), "s5_iv_results.md");
print "S5b IV export returned";
