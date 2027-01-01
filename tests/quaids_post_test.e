/*
** quaids_post_test.e
**
** Stage C (fresh-user audit U9, U3, U10, U14, U11, U2): src/quaidspost.src.
** Each helper is checked against the existing procedure whose manual
** workaround it replaces (exact equality where the arithmetic is the same),
** and against a second, independent route:
**   quaidsEvalPoint     = wfOut.evalIntcpt/... (workflow and survey
**                         workflow), and the plain column means
**   quaidsSetNames      names set, estimates untouched
**   quaidsTier          README tier table, and the scenario engine's tier
**   quaidsAddEndogTest  = quaidsExogeneityTest and wfOut.endogTest*, and
**                         = the exogenous fit's auxiliary-IV test
**   quaidsRobustFullFit = quaidsRobustFit + quaidsRobustCovariance, and
**                         = wfOut.robustBestB/V
**   printQuaidsWorkflow runs on converged, non-converged, weighted,
**                         scenario and exogenous results
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_post_test.e
*/

new;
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
#include ../src/quaidssurvey.src
#include ../src/quaidsreplicate.src
#include ../src/quaidsscenario.src
#include ../src/quaidspost.src
#include quaidsfixtures.src;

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

/* captured printer output: print into a file, read it back */
proc (1) = has(sa, needle);
    retp(maxc(strindx(sa, needle, 1)) > 0);
endp;

proc (1) = capWorkflow(struct quaidsWorkflowOut wf, seType);
    local sa;
    output file = post_test_capture.txt reset;
    call printQuaidsWorkflow(wf, seType);
    output off;
    sa = getf("post_test_capture.txt", 0);
    call deleteFile("post_test_capture.txt");
    retp(sa);
endp;

{ w, intcpt, prices, totexp, instr, trueParams } = _quaidsSyntheticDGP(1000, 204, 0, 1);

struct quaidsControl aCtlS, aCtlQ, aCtlA, aCtlN;
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
aCtl = quaidsSetHomogeneity(aCtl, 1);

qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
wfOut = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl);

/* --- U9 quaidsEvalPoint --- */
{ ip, pp, tp } = quaidsEvalPoint(qOut, prices, totexp);
call check(rows(ip) == 1 + qOut.nint and ip[1] == 1, "evalPoint: intercept point has the constant first (1 + nint rows)");
call check(maxAbs(ip, wfOut.evalIntcpt) == 0, "evalPoint: intercept point == wfOut.evalIntcpt exactly");
call check(maxAbs(pp, wfOut.evalPrices) == 0, "evalPoint: prices point == wfOut.evalPrices exactly");
call check(maxAbs(tp, wfOut.evalTotexp) == 0, "evalPoint: totexp point == wfOut.evalTotexp exactly");
call check(maxAbs(pp, meanc(prices)) < 1e-14 and abs(tp - meanc(totexp)) < 1e-14
    and maxAbs(ip[2:rows(ip)], meanc(intcpt)) < 1e-14, "evalPoint: equals the plain column means");
elasOut = quaidsElasFit(qOut.bestB, qOut.bestV, ip, pp, tp, aCtl);
call check(maxAbs(elasOut.er, wfOut.incomeElas) == 0 and maxAbs(elasOut.epc, wfOut.compPriceElas) == 0,
    "evalPoint: quaidsElasFit at the point == the workflow's elasticities");

wt = 0.5 + (seqa(1, 1, rows(w)) % 7)/7;
qW = quaidsFit(w, intcpt, prices, totexp, instr, aCtl, wt);
wfS = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, wt);
{ ipw, ppw, tpw } = quaidsEvalPoint(qW, prices, totexp, wt);
call check(maxAbs(ipw, wfS.evalIntcpt) == 0 and maxAbs(ppw, wfS.evalPrices) == 0 and maxAbs(tpw, wfS.evalTotexp) == 0,
    "evalPoint: weighted point == quaidsSurveyWorkflowFit's evaluation point exactly");
call check(maxAbs(ppw, (prices'wt)/sumc(wt)) < 1e-13, "evalPoint: weighted prices point == sum(wt .* p) / sum(wt)");
call check(_quaidsPostFinite(wt) == 1 and _quaidsPostFinite(wt|__INFp) == 0 and _quaidsPostFinite(wt|(__INFp - __INFp)) == 0
    and _quaidsPostFinite(wt|miss(0, 0)) == 0 and _quaidsPostFinite(-__INFp) == 0, "evalPoint: finiteness check rejects inf, -inf, NaN and missing");

/* --- U3 quaidsSetNames / quaidsNameVector --- */
gn = "Food" $| "Housing" $| "Transportation" $| "Clothing" $| "Other";
q2 = quaidsSetNames(qOut, gn, "Age", "Income");
call check(q2.wnam[1] $== "Food" and q2.wnam[2] $== "Housing" and q2.wnam[3] $== "Transpor",
    "setNames: good names set, long name cut to 8 characters");
call check(rows(q2.wnam) == 5 and type(q2.wnam) == 6, "setNames: wnam stays a 5 x 1 legacy character matrix");
call check(rows(q2.xnam) == 2 and q2.xnam[1] $== "CONSTANT" and q2.xnam[2] $== "Age", "setNames: shifter names after CONSTANT");
call check(q2.znam[1] $== "Income", "setNames: instrument name");
call check(maxAbs(q2.bestB, qOut.bestB) == 0 and maxAbs(q2.bestV, qOut.bestV) == 0 and q2.model $== qOut.model,
    "setNames: estimates unchanged");
q3 = quaidsSetNames(qOut, 0$+gn);
call check(q3.wnam[5] $== "Other" and q3.xnam[2] $== qOut.xnam[2] and q3.znam[1] $== qOut.znam[1],
    "setNames: character-matrix input; shifter and instrument names kept when 0");
nv = quaidsNameVector(gn);
call check(type(nv) == 6 and rows(nv) == 5 and nv[3] $== "Transpor", "nameVector: string array -> legacy 5 x 1");
call check(quaidsNameVector(nv) $== nv, "nameVector: idempotent on a legacy vector");
call check(quaidsNameVector("Fuel") $== "Fuel", "nameVector: single string");
elasOut.wnam = q2.wnam;
print "printQuaidsElas with named goods:";
call printQuaidsElas(elasOut);
print "printQuaids with named goods:";
call printQuaids(q2);

/* --- U10 tiers --- */
call check(quaidsTier(qOut) $== "Stable", "tier: IV LA-AIDS is Stable");
call check(quaidsTier(qOut) $== _qsTier(qOut.model), "tier: matches the scenario engine's tier for an IV fit");
call check(quaidsWorkflowTier(wfOut) $== "Stable", "tier: workflow LA-AIDS is Stable");
aCtlS = aCtl;
aCtlS.linear = 0;
qS = quaidsFit(w, intcpt, prices, totexp, instr, aCtlS);
call check(qS.model $== "Stone QUAIDS" and quaidsTier(qS) $== "Experimental", "tier: Stone QUAIDS is Experimental");
aCtlQ = aCtl;
aCtlQ.linear = 0;
aCtlQ.maxiter = 100;
qQ = quaidsFit(w, intcpt, prices, totexp, instr, aCtlQ);
call check(quaidsTier(qQ) $== "Experimental", "tier: QUAIDS is Experimental");
aCtlA = aCtl;
aCtlA.maxiter = 100;
qA = quaidsFit(w, intcpt, prices, totexp, instr, aCtlA);
call check(qA.model $== "AIDS" and quaidsTier(qA) $== "Experimental", "tier: iterated AIDS is Experimental");
aCtlX = quaidsSetExpenditureMode(aCtl, "exogenous");
qX = quaidsFit(w, intcpt, prices, totexp, instr, aCtlX);
call check(qX.model $== "LA-AIDS" and quaidsTier(qX) $== "Experimental", "tier: exogenous-mode LA-AIDS is Experimental");
wfX = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtlX);
call check(quaidsWorkflowTier(wfX) $== "Experimental", "tier: exogenous-mode workflow is Experimental");

/* --- U14 quaidsAddEndogTest --- */
call check(qOut.endogTestValid == 0 and scalmiss(qOut.endogTestStat), "endog: quaidsFit leaves the IV-fit fields missing (unchanged)");
qE = quaidsAddEndogTest(qOut);
{ st0, pv0, df0 } = quaidsExogeneityTest(qOut);
call check(qE.endogTestValid == 1 and qE.endogTestStat == st0 and qE.endogTestPval == pv0 and qE.endogTestDf == df0,
    "endog: filled fields == quaidsExogeneityTest exactly");
call check(qE.endogTestStat == wfOut.endogTestStat and qE.endogTestPval == wfOut.endogTestPval,
    "endog: filled fields == wfOut.endogTest* exactly");
call check(abs(qE.endogTestStat - qX.endogTestStat) <= 1e-8*maxc(1|abs(qX.endogTestStat)),
    "endog: IV-fit test == the exogenous fit's auxiliary-IV test");
call check(maxAbs(qE.bestB, qOut.bestB) == 0 and qE.endogTestReason $== "", "endog: estimates unchanged, no reason");
qXE = quaidsAddEndogTest(qX);
call check(qXE.endogTestStat == qX.endogTestStat and qXE.endogTestValid == qX.endogTestValid,
    "endog: exogenous fit returned unchanged");
aCtlN = aCtlQ;
aCtlN.maxiter = 2;
qN = quaidsFit(w, intcpt, prices, totexp, instr, aCtlN);
qNE = quaidsAddEndogTest(qN);
call check(qN.converged == 0 and qNE.endogTestValid == 0 and qNE.endogTestReason $== "IV fit did not converge",
    "endog: non-converged fit flagged, as in the workflow");

/* --- U11 quaidsRobustFullFit --- */
rf = quaidsRobustFullFit(qOut, w, prices, totexp, aCtl);
rOut = quaidsRobustFit(qOut, w, prices, totexp, aCtl);
{ bF, vF } = quaidsRobustCovariance(qOut, rOut, aCtl);
call check(maxAbs(rf.b, rOut.b) == 0 and maxAbs(rf.v, rOut.v) == 0 and maxAbs(rf.se, rOut.se) == 0,
    "robustFull: reduced basis == quaidsRobustFit exactly");
call check(maxAbs(rf.bestB, bF) == 0 and maxAbs(rf.bestV, vF) == 0, "robustFull: full basis == quaidsRobustCovariance exactly");
call check(maxAbs(rf.bestB, wfOut.robustBestB) == 0 and maxAbs(rf.bestV, wfOut.robustBestV) == 0,
    "robustFull: full basis == wfOut.robustBestB/V exactly");
call check(maxAbs(rf.bestB, qOut.bestB) < 1e-10, "robustFull: point estimate is the fit's bestB");
k = rows(rf.bestB);
call check(abs(rf.bestSE[3, 2] - sqrt(rf.bestV[k + 3, k + 3])) < 1e-15 and rows(rf.bestSE) == k and cols(rf.bestSE) == 5,
    "robustFull: bestSE has bestB's shape, element [3,2] = sqrt(bestV[k+3,k+3])");
cl = ceil(seqa(1, 1, rows(w))/10);
rfc = quaidsRobustFullFit(qW, w, prices, totexp, aCtl, cl, wt);
rOc = quaidsRobustFit(qW, w, prices, totexp, aCtl, cl, wt);
{ bFc, vFc } = quaidsRobustCovariance(qW, rOc, aCtl);
call check(maxAbs(rfc.bestV, vFc) == 0 and rfc.nClusters == 100, "robustFull: cluster + weight == the two-step call exactly");
/* plumbing only: v is passed through as in quaidsExogeneityTest (the robust test itself is not validated) */
{ st1, pv1, df1 } = quaidsExogeneityTest(qOut, rf.bestV);
qER = quaidsAddEndogTest(qOut, rf.bestV);
call check(qER.endogTestStat == st1, "endog: robust v == quaidsExogeneityTest(qOut, v)");

/* --- U2 printQuaidsWorkflow --- */
struct quaidsWorkflowOut wfC;
struct quaidsControl aCtlU;
/* converged IV LA-AIDS, homogeneity + symmetry, exactly identified (one instrument) */
cap = capWorkflow(wfOut, "classical");
call check(wfOut.converged == 1 and wfOut.symValid == 1 and has(cap, "Symmetry (given homogeneity): chi2(")
    and has(cap, "Overidentification: not computed (exactly identified") and not has(cap, "Overidentification, eq.")
    and has(cap, "FIRST STAGE") and has(cap, "Quadratic term: not applicable (linear model)"),
    "printer: converged IV fit prints symmetry, exact identification, the first stage (captured)");
/* overidentified: three instruments, chi2 with ninst - nu = 2 degrees of freedom */
ins3 = instr ~ (instr - meanc(instr))^2 ~ (instr - meanc(instr))^3;
wfO = quaidsWorkflowFit(w, intcpt, prices, totexp, ins3, aCtl);
call check(wfO.overidValid == 1 and wfO.overidDf == 2, "overid: three instruments give ninst - nu = 2 degrees of freedom");
call check(maxAbs(wfO.overidPvf, cdfchic(wfO.overidFstat, 2)) < 1e-14, "overid: p-value is the chi2(2) upper tail of the statistic");
cap = capWorkflow(wfO, "classical");
call check(has(cap, "Overidentification, eq. 1: chi2(2) = " $+ ftos(wfO.overidFstat[1], "%*.*lf", 1, 3)
    $+ ", p = " $+ ftos(wfO.overidPvf[1], "%*.*lf", 1, 4)) and not has(cap, ": F = "),
    "printer: overidentification printed as chi2(df), not F (captured)");
/* non-converged: no demand-system inference, first stage still shown */
wfN = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtlN);
cap = capWorkflow(wfN, "classical");
call check(wfN.converged == 0 and has(cap, "Not reported: the fit did not converge") and not has(cap, "Symmetry (")
    and not has(cap, "Overidentification") and not has(cap, "Quadratic term") and not has(cap, "chi2(")
    and has(cap, "FIRST STAGE") and not has(cap, "PREDICTED BUDGET SHARES"),
    "printer: non-converged workflow prints no demand-system inference, keeps the first stage (captured)");
call check(wfN.postValid == 0, "printer: non-converged workflow printed (postValid = 0)");
/* a failed iterate that still carries filled test fields */
wfC = wfO;
wfC.converged = 0;
cap = capWorkflow(wfC, "classical");
call check(wfC.symValid == 1 and wfC.overidValid == 1 and not has(cap, "chi2(") and has(cap, "Not reported"),
    "printer: test fields set on a failed iterate are not printed (captured)");
/* symmetry inversion failed vs homogeneity off */
wfC = wfOut;
wfC.symValid = 0;
cap = capWorkflow(wfC, "classical");
call check(has(cap, "Symmetry: not available (the symmetry-constrained step failed") and not has(cap, "homogeneity not imposed"),
    "printer: failed symmetry inversion reported as such (captured)");
aCtlU = quaidsSetHomogeneity(aCtl, 0);
wfU = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtlU);
cap = capWorkflow(wfU, "classical");
call check(wfU.homogeneous == 0 and has(cap, "Symmetry: not computed (homogeneity not imposed)") and not has(cap, "step failed"),
    "printer: homogeneity off reported as such (captured)");
/* exogenous mode vs exact identification */
cap = capWorkflow(wfX, "classical");
call check(has(cap, "Overidentification: not defined in exogenous mode") and not has(cap, "exactly identified"),
    "printer: exogenous mode reported as such, not as exact identification (captured)");
/* robust SEs unavailable */
wfC = wfOut;
wfC.postRobustValid = 0;
cap = capWorkflow(wfC, "robust");
call check(has(cap, "Robust SEs are not available; classical SEs in parentheses.") and not has(cap, "robust SE"),
    "printer: robust request without robust SEs falls back to classical, says so (captured)");
cap = capWorkflow(wfOut, "robust");
call check(has(cap, "Price elasticities with robust SEs in parentheses.") and has(cap, "robust SE"),
    "printer: robust SEs printed when available (captured)");

print "printQuaidsWorkflow (classical):";
call printQuaidsWorkflow(wfOut);
print "printQuaidsWorkflow (robust):";
call printQuaidsWorkflow(wfOut, "robust");
wfOut.wnam = q2.wnam;
print "printQuaidsWorkflow with named goods:";
call printQuaidsWorkflow(wfOut);
print "printQuaidsWorkflow (survey-weighted):";
call printQuaidsWorkflow(wfS);
p1 = pp;
p1[2] = p1[2] + .1;
wfSc = quaidsWorkflowScenarioFit(w, intcpt, prices, totexp, instr, aCtl, ip, pp, p1, tp);
print "printQuaidsWorkflow (scenario):";
call printQuaidsWorkflow(wfSc, "robust");
print "printQuaidsWorkflow (exogenous):";
call printQuaidsWorkflow(wfX);
print "printQuaidsWorkflow (not converged):";
call printQuaidsWorkflow(wfN);
call check(1, "printer: every printQuaidsWorkflow call above returned");

print;
print "-----------------------------------------------------------";
if nfail == 0;
    print ftos(ncheck, "POST-ESTIMATION HELPERS TEST: ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print ftos(nfail, "POST-ESTIMATION HELPERS TEST: %*.*lf CHECKS FAILED", 1, 0);
endif;
print "-----------------------------------------------------------";
