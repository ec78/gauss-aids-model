/*
** quaids_pubtable_names_test.e
**
** Stage D review (0.8.0): ptModelFromQuaids()/ptFromQuaids() keep full
** GAMMA_<good> row names. Before 0.8.0 they were built as 8-character
** legacy cells, so Food and Footwear both became GAMMA_Fo and their rows
** merged in the compared table. Isolated from quaids_pubtable_test.e (IV
** fit only, no exogenous export, which stopped before 0.8.0), so it also
** runs unchanged at the base commit, where it fails.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_pubtable_names_test.e
*/

new;
library pubtable;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidstests.src
#include ../src/quaidswelfare.src
#include ../src/quaidsrobust.src
#include ../src/quaidsdiagnostics.src
#include ../src/quaidsstability.src
#include ../src/quaidsworkflow.src
#include ../src/quaidsendog.src
#include ../src/quaidsreplicate.src
#include ../src/quaidsscenario.src
#include ../src/quaidspost.src
#include ../src/pubtable_quaids.src;
#include quaidsfixtures.src;

nfail = 0;
ncheck = 0;

proc (0) = check(cond, label);
    ncheck = ncheck + 1;
    if cond;
        print "PASS  " $+ label;
    else;
        print "FAIL  " $+ label;
        nfail = nfail + 1;
    endif;
endp;

aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(400, 11, 1, 1);
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
n = qOut.n;
coefTbl = ptFromQuaids(qOut);

gn = "Food" $| "Footwear";
i = 3;
do while i <= n;
    gn = gn $| ("Good" $+ ftos(i, "%*.*lf", 1, 0));
    i = i + 1;
endo;
qN = quaidsSetNames(qOut, gn);
mN = ptModelFromQuaids("g1", qN, 1);
call check(mN.termNames[qN.nint + 2] $== "GAMMA_Food", "ptModelFromQuaids: the first gamma row is named GAMMA_Food");
call check(mN.termNames[qN.nint + 3] $== "GAMMA_Footwear", "ptModelFromQuaids: the second gamma row is named GAMMA_Footwear (not cut to GAMMA_Fo)");
tblN = ptFromQuaids(qN);
call check(rows(tblN.body) == rows(coefTbl.body), "ptFromQuaids: Food and Footwear stay distinct rows in the compared table");

print;
if nfail == 0;
    print "PUBTABLE NAMES TEST: ALL " $+ ftocv(ncheck, 1, 0) $+ " CHECKS PASSED";
else;
    print "PUBTABLE NAMES TEST: " $+ ftocv(nfail, 1, 0) $+ " CHECKS FAILED";
endif;
