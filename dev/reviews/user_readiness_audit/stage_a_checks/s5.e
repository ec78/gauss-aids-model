new;
#include quaids.sdf
library pubtable, quaids;
#include pubtable_quaids.src
#include ../../../../examples/example_data.src
{ w, intcpt, prices, totexp, instr } = quaidsExampleData(3000, 204);
aCtl = quaidsControlCreate(); aCtl.linear = 1; aCtl.maxiter = 1;
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
qEx = quaidsFit(w, intcpt, prices, totexp, 0, aCtl);
print "S5 exogenous=" qEx.exogenous " nu=" qEx.nu " rows(bestB)=" rows(qEx.bestB) " rows(xnam)=" rows(qEx.xnam) " rows(wnam)=" rows(qEx.wnam);
print "S5 type(unam)=" type(qEx.unam) " rows(unam)=" rows(qEx.unam);
print $qEx.unam;
coefTbl = ptFromQuaids(qEx);
call ptExport(coefTbl, "s5_results.md");
print "S5 ptExport returned";
aCtl2 = quaidsControlCreate(); aCtl2.linear = 1; aCtl2.maxiter = 1;
qIv = quaidsFit(w, intcpt, prices, totexp, instr, aCtl2);
print "S5 IV rows(bestB)=" rows(qIv.bestB) " rows(unam)=" rows(qIv.unam);
call ptExport(ptFromQuaids(qIv), "s5_iv_results.md");
