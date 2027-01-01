/*
** quaids_pubtable_ext_test.e
**
** Stage C (fresh-user audit U4): src/pubtable_quaidsext.src. Needs the
** pubtable package (skipped with run_source_tests.ps1 -SkipPubtable).
**   ptModelFromQuaidsV / ptFromQuaidsV: with v = qOut.bestV the estimates
**     and SEs equal ptModelFromQuaids(); with a robust v the SEs are the
**     robust ones; a non-converged fit is refused (guard_error_cases);
**     an exogenous-mode fit (no u row) exports, where ptFromQuaids() stops
**   ptTablesFromQuaidsWorkflowV: "classical" == ptTablesFromQuaidsWorkflow(),
**     "robust" carries the *RobustSE fields
**   ptFromQuaidsWelfare / ptFromQuaidsIncidence: values and SEs
**   Stage C review fixes: GAMMA_ row names are native strings, so goods
**     that share their first characters (Food, Footwear) stay distinct all
**     the way to the compared table; incidence group labels keep enough
**     precision for non-integer codes (1.1, 1.2, 1.3), for both SE sources
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_pubtable_ext_test.e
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
#include ../src/quaidsendog.src
#include ../src/quaidsdiagnostics.src
#include ../src/quaidsstability.src
#include ../src/quaidsworkflow.src
#include ../src/quaidsreplicate.src
#include ../src/quaidsscenario.src
#include ../src/quaidspost.src
#include ../src/pubtable_quaids.src;
#include ../src/pubtable_quaidsext.src;
#include quaidsscenariofixtures.src;

nfail = 0;
ncheck = 0;

proc (0) = check(cond, label);
    local i;
    i = ncheck + 1;
    ncheck = i;
    if cond;
        print "PASS  " $+ label;
    else;
        print "FAIL  " $+ label;
        nfail = nfail + 1;
    endif;
endp;

proc (1) = maxAbs(a, b);
    retp(maxc(maxc(abs(a - b))));
endp;

proc (1) = hasNote(struct ptTable tbl, txt);
    local i;
    i = 1;
    do while i <= rows(tbl.notes);
        if strindx(tbl.notes[i], txt, 1) > 0;
            retp(1);
        endif;
        i = i + 1;
    endo;
    retp(0);
endp;

{ w, zi, pr, tx, instr, bTrue } = quaidsScenarioFixture(1, .02, 77);
n = cols(w);
struct quaidsControl aL;
aL = quaidsControlCreate();
aL.linear = 1;
aL.maxiter = 1;
aL = quaidsSetHomogeneity(aL, 1);

qOut = quaidsFit(w, zi, pr, tx, instr, aL);
k = rows(qOut.bestB);

/* --- coefficient tables --- */
m0 = ptModelFromQuaids("g2", qOut, 2);
mV = ptModelFromQuaidsV("g2", qOut, 2, 0);
call check(maxAbs(mV.estimates, m0.estimates) == 0 and maxAbs(mV.stdErrors, m0.stdErrors) == 0
    and mV.termNames $== m0.termNames, "ptModelFromQuaidsV(v = 0) == ptModelFromQuaids exactly");
rf = quaidsRobustFullFit(qOut, w, pr, tx, aL);
mR = ptModelFromQuaidsV("g2", qOut, 2, rf.bestV);
call check(maxAbs(mR.stdErrors, rf.bestSE[., 2]) < 1e-15 and maxAbs(mR.estimates, qOut.bestB[., 2]) == 0,
    "ptModelFromQuaidsV(robust v): SEs == quaidsRobustFullFit bestSE");
t0 = ptFromQuaids(qOut);
tV = ptFromQuaidsV(qOut, 0, "classical");
call check(tV.body $== t0.body and tV.rowNames $== t0.rowNames and tV.title $== t0.title, "ptFromQuaidsV(v = 0): body == ptFromQuaids");
call check(hasNote(tV, "classical") and hasNote(tV, "Stable"), "ptFromQuaidsV: notes name the SE type and the tier");
tR = ptFromQuaidsV(qOut, rf.bestV, "robust (HC)");
call check(rows(tR.body) == rows(t0.body) and not (tR.body $== t0.body) and hasNote(tR, "robust (HC)"),
    "ptFromQuaidsV(robust v): same layout, different SEs");

/* distinct GAMMA_ names for goods sharing their first characters */
gn = "Food" $| "Footwear";
i = 3;
do while i <= n;
    gn = gn $| ("Good" $+ ftos(i, "%*.*lf", 1, 0));
    i = i + 1;
endo;
qN = quaidsSetNames(qOut, gn);
tN = ptFromQuaidsV(qN, 0, "classical");
rnN = tN.rowNames;
nonEmpty = 0;
nDup = 0;
i = 1;
do while i <= rows(rnN);
    if rnN[i] $/= "";
        nonEmpty = nonEmpty + 1;
        j = i + 1;
        do while j <= rows(rnN);
            if lower(rnN[i]) $== lower(rnN[j]);
                nDup = nDup + 1;
            endif;
            j = j + 1;
        endo;
    endif;
    i = i + 1;
endo;
hasFood = 0;
hasFoot = 0;
i = 1;
do while i <= rows(rnN);
    hasFood = hasFood or (rnN[i] $== "GAMMA_Food");
    hasFoot = hasFoot or (rnN[i] $== "GAMMA_Footwear");
    i = i + 1;
endo;
call check(hasFood and hasFoot and nDup == 0 and rows(tN.body) == rows(t0.body),
    "ptFromQuaidsV: GAMMA_Food and GAMMA_Footwear stay distinct through ptModelCompare (no merged rows)");
mN = ptModelFromQuaidsV("g1", qN, 1, 0);
call check(mN.termNames[qN.nint + 2] $== "GAMMA_Food" and mN.termNames[qN.nint + 3] $== "GAMMA_Footwear",
    "ptModelFromQuaidsV: native-string GAMMA_ term names, not cut to 8 characters");

aX = quaidsSetExpenditureMode(aL, "exogenous");
qX = quaidsFit(w, zi, pr, tx, instr, aX);
tblX = ptFromQuaidsV(qX, 0, "classical");
call check(qX.nu == 0 and rows(tblX.rowNames) == rows(tblX.body) and hasNote(tblX, "Experimental"),
    "ptFromQuaidsV: exogenous-mode fit exports (no u row; tier Experimental)");
mX = ptModelFromQuaidsV("g1", qX, 1, 0);
call check(rows(mX.termNames) == rows(qX.bestB), "ptModelFromQuaidsV: exogenous fit has one name per row");

/* --- workflow tables --- */
h0 = 17;
d = .1~0~-.05~.02;
wf = quaidsWorkflowScenarioFit(w, zi, pr, tx, instr, aL, 1|zi[h0, .]', pr[h0, .]', (pr[h0, .] + d)', tx[h0]);
w0 = ptTablesFromQuaidsWorkflow(wf);
wC = ptTablesFromQuaidsWorkflowV(wf, "classical");
wR = ptTablesFromQuaidsWorkflowV(wf, "robust");
call check(rows(wC) == 5 and rows(wR) == 5, "workflowV: five tables with a welfare scenario");
ok = 1;
i = 1;
do while i <= 5;
    ok = ok and (wC[i].body $== w0[i].body);
    i = i + 1;
endo;
call check(ok, "workflowV(classical): every body == ptTablesFromQuaidsWorkflow");
cl = wR[1].body[2, 1];
cl = strsect(cl, 2, strlen(cl) - 2);
print "" $+ "robust share SE cell: " $+ cl;
call check(abs(stof(cl) - wf.sharesRobustSE[1]) < 5e-4 and abs(wf.sharesRobustSE[1] - wf.sharesSE[1]) > 1e-6,
    "workflowV(robust): share SE cell is sharesRobustSE");
call check(wR[3].body[2, 1] $== "(" $+ ptFormatMatrix(wf.priceElasRobustSE[1, 1], 3) $+ ")"
    and wC[3].body[2, 1] $== "(" $+ ptFormatMatrix(wf.priceElasSE[1, 1], 3) $+ ")"
    and not (wR[3].body[2, 1] $== wC[3].body[2, 1]), "workflowV: price-elasticity SE cells are the robust / classical SEs");
call check(hasNote(wR[5], "robust") and hasNote(wC[1], "classical"), "workflowV: SE type in the notes");

/* --- welfare and incidence --- */
wOut = quaidsWelfareFit(wf.bestB, wf.bestV, 1|zi[h0, .]', pr[h0, .]', (pr[h0, .] + d)', tx[h0], aL);
tW = ptFromQuaidsWelfare(wOut);
call check(rows(tW.rowNames) == 4 and abs(stof(tW.body[1, 1]) - wOut.cv) < 5e-4 and abs(stof(tW.body[3, 1]) - wOut.ev) < 5e-4,
    "ptFromQuaidsWelfare: CV and EV rows");

hh = _qsfHouseholds();
des = _qsfDesign(hh);
grp = quaidsWeightedQuantileGroups(tx, des.weight, 3);
sc = quaidsScenarioPrice("d", d);
inc = quaidsWelfareIncidenceFit(qOut.bestB, qOut.bestV, zi, pr, sc, tx, aL, des, grp);
tI = ptFromQuaidsIncidence(inc, "design");
tP = ptFromQuaidsIncidence(inc, "param");
call check(rows(tI.body) == 2*(inc.nGroups + 1) and cols(tI.body) == 4, "ptFromQuaidsIncidence: value and SE row per group, 4 columns");
call check(abs(stof(tI.body[1, 1]) - inc.cv[1, 2]) < 5e-4 and abs(stof(tI.body[2*inc.nGroups + 1, 2]) - 100*inc.cv[inc.nGroups + 1, 3]) < 5e-4,
    "ptFromQuaidsIncidence: mean CV (group 1) and CV % (All)");
call check(tI.rowNames[2*inc.nGroups + 1] $== "All" and hasNote(tI, "sampling design") and hasNote(tP, "parameter"),
    "ptFromQuaidsIncidence: All row and SE source note");

/* non-integer group codes keep distinct labels; both SE sources */
grp2 = 1 + grp/10;
inc2 = quaidsWelfareIncidenceFit(qOut.bestB, qOut.bestV, zi, pr, sc, tx, aL, des, grp2);
tI2 = ptFromQuaidsIncidence(inc2, "design");
tP2 = ptFromQuaidsIncidence(inc2, "param");
call check(inc2.nGroups == 3 and tI2.rowNames[1] $== "G1.1" and tI2.rowNames[3] $== "G1.2" and tI2.rowNames[5] $== "G1.3"
    and tI2.rowNames[7] $== "All" and tP2.rowNames $== tI2.rowNames, "ptFromQuaidsIncidence: codes 1.1, 1.2, 1.3 label G1.1, G1.2, G1.3 and All (both SE sources)");
call check(tI2.body $== tI.body and tP2.body $== tP.body and tI.rowNames[1] $== "G1" and tI.rowNames[5] $== "G3",
    "ptFromQuaidsIncidence: same groups, same cells; integer codes still label G1..G3");
call check(_ptQxGroupLabels(1|(1 + 1e-9)|2) $== ("G1"$|"G1.000000001"$|"G2"), "group labels: codes 1 and 1 + 1e-9 stay distinct");

call ptExport(tR, "pubtable_ext_test_coef.md");
call ptExport(tI, "pubtable_ext_test_inc.csv");
call check(filesa("pubtable_ext_test_coef.md") $== "pubtable_ext_test_coef.md" and filesa("pubtable_ext_test_inc.csv") $== "pubtable_ext_test_inc.csv",
    "export: robust coefficient and incidence tables written");
ok = deletefile("pubtable_ext_test_coef.md");
ok = deletefile("pubtable_ext_test_inc.csv");

print;
print "-----------------------------------------------------------";
if nfail == 0;
    print ftos(ncheck, "PUBTABLE EXTENSION TEST: ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print ftos(nfail, "PUBTABLE EXTENSION TEST: %*.*lf CHECKS FAILED", 1, 0);
endif;
print "-----------------------------------------------------------";
