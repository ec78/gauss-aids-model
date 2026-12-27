/*
** quaids_exog_workflow_test.e
**
** Stage O13 (owner decision O13, dev/experiments/dc2_exogenous/README.md
** section 5 item 6): workflow-helper checks for the exogenous-expenditure
** mode, against what the public docs state
** (docs/command-reference/quaidsWorkflowFit.md,
** quaidsWorkflowScenarioFit.md, quaidsEndogeneityFit.md,
** quaidsSetExpenditureMode.md, quaidsPreflight.md).
**
** External references (committed, reused with their own tolerances; no new
** claims): Blanciforti86 rows 1-32,
**  - tests/fixtures/published/r_exogenous_reference_output.txt A3
**    (micEconAids aidsEst LA, no restrictions = OLS per equation, 1e-9) and
**    B1 (aidsEst IL, iterated AIDS, no restrictions, 1e-8), reached here
**    through quaidsWorkflowFit() instead of quaidsFit();
**  - python_exogenous_reference_output.txt "Cpy Wald generated-regressor
**    corrected" 24.9032733587 (numpy, 1e-7 relative) for the endogeneity
**    test of the LA-AIDS no-restriction model;
**  - D1 weak-IV numbers (R car/sandwich and statsmodels, 1e-8 relative):
**    classical partial F 27.0918235786, HC1 24.0580318601, CR1 (8 blocks
**    of 4 rows) 11.6367751911, partial R2 0.510282407959.
** Everything else is an internal-consistency check against the documented
** sibling procedures (quaidsFit, quaidsPreflight, quaidsSharesFit,
** quaidsElasFit, quaidsRobustFit/quaidsRobustCovariance, quaidsWelfareFit,
** quaidsQuadraticTest, quaidsEndogeneityFit, quaidsWeakIVFit).
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_exog_workflow_test.e
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src
#include ../src/quaidstests.src
#include ../src/quaidswelfare.src
#include ../src/quaidsrobust.src
#include ../src/quaidsendog.src
#include ../src/quaidsdiagnostics.src
#include ../src/quaidsstability.src
#include ../src/quaidsworkflow.src
#include quaidsfixtures.src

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

proc (1) = relErr(a, b);
    retp(maxc(maxc(abs(a - b)./abs(b))));
endp;

/* number of occurrences of needle in a text file written by `output file` */
proc (1) = countInFile(fname, needle);
    local s, k, c;
    s = getf(fname, 0);
    c = 0;
    k = strindx(s, needle, 1);
    do while k > 0;
        c = c + 1;
        k = strindx(s, needle, k + 1);
    endo;
    retp(c);
endp;

warnTxt = "WARNING: log total expenditure treated as EXOGENOUS";

/* =================== Blanciforti86: external references =================== */
data = loadd("fixtures/published/blanciforti86_food32.csv");
wB = data[., "wFood1" "wFood2" "wFood3" "wFood4"];
pB = ln(data[., "pFood1" "pFood2" "pFood3" "pFood4"]);
xB = ln(data[., "xFood"]);
zB = ln(data[., "xAgg"]);
clB = ceil(seqa(1, 1, 32)/4);

aCtl = quaidsControlCreate();
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
aCtl.linear = 1;
aCtl.maxiter = 1;
aCtl.homogenous = 0;

wfB = quaidsWorkflowFit(wB, 0, pB, xB, zB, aCtl);
a3al = -0.0517471903029|0.183436889794|0.245050649353;
a3be = 0.119830106468|-0.0254259712872|-0.063273362499;
a3ga = { 0.118652319188 -0.0480077757707 -0.0353038076922 0.000298151368392,
        -0.126421262417 0.150342840252 0.0445901464078 -0.0540075700872,
        -0.00486530618151 -0.0231893533943 0.0276106134115 -0.000515363124303 };
call check(wfB.expenditureMode $== "exogenous" and maxAbs(wfB.bestB[1, 1:3]', a3al) < 1e-9
    and maxAbs(wfB.bestB[6, 1:3]', a3be) < 1e-9 and maxAbs(wfB.bestB[2:5, 1:3]', a3ga) < 1e-9,
    "Blanciforti86 exogenous LA-AIDS hom=0 via quaidsWorkflowFit: bestB equals micEconAids A3 (OLS per equation) to 1e-9");
call check(wfB.endogTestValid == 1 and wfB.endogTestDf == 3 and abs(wfB.endogTestStat/24.9032733587 - 1) < 1e-7,
    "Blanciforti86 exogenous LA-AIDS hom=0 workflow: endogeneity Wald equals the numpy reference 24.9032733587 (1e-7 rel.), df 3");
call check(wfB.endogTestReject05 == (wfB.endogTestPval < .05) and wfB.endogTestReject05 == 1,
    "workflow endogTestReject05 is endogTestPval < 0.05 (here 1)");
call check(relErr(wfB.ivPartialF, 27.0918235786) < 1e-8 and relErr(wfB.ivRobustF, 24.0580318601) < 1e-8
    and relErr(wfB.ivPartialRsq, 0.510282407959) < 1e-8,
    "Blanciforti86 exogenous workflow: classical, HC1 partial F and partial R2 equal R/statsmodels D1 (1e-8 rel.)");
call check(wfB.ivWeak10Size == 0, "Blanciforti86 exogenous workflow: ivWeak10Size = 0 (F 27.1 above the Stock-Yogo 10% size value 16.38)");

wfBc = quaidsWorkflowFit(wB, 0, pB, xB, zB, aCtl, clB);
call check(relErr(wfBc.ivRobustF, 11.6367751911) < 1e-8 and wfBc.ivPartialF == wfB.ivPartialF
    and wfBc.endogTestStat == wfB.endogTestStat and wfBc.robustNClusters == 8,
    "Blanciforti86 exogenous workflow with clusterId: ivRobustF is CR1 and equals R/statsmodels D1 (1e-8 rel.); classical numbers unchanged");

aCtlIV = quaidsControlCreate();
aCtlIV.linear = 1; aCtlIV.maxiter = 1; aCtlIV.homogenous = 0;
wfBiv = quaidsWorkflowFit(wB, 0, pB, xB, zB, aCtlIV);
call check(wfBiv.expenditureMode $== "iv" and abs(wfBiv.endogTestStat/24.9032733587 - 1) < 1e-7
    and abs(wfBiv.endogTestStat - wfB.endogTestStat) < 1e-10*wfB.endogTestStat,
    "Blanciforti86 IV-mode LA-AIDS workflow: same endogeneity Wald (own IV fit) as the exogenous workflow's auxiliary fit");

struct quaidsControl aCtlI;
aCtlI = aCtl;
aCtlI.maxiter = 500;
aCtlI.err = 1e-10;
wfBi = quaidsWorkflowFit(wB, 0, pB, xB, 0, aCtlI);
b1al = -0.049308685444|0.181728826033|0.243184864328;
b1be = 0.118682361294|-0.0242627571801|-0.0622207179627;
b1ga = { 0.0859741982594 -0.0464567791093 -0.022423852746 0.0184384568117,
        -0.119690038626 0.149566403427 0.0420798698169 -0.0575201717538,
         0.0122912253803 -0.0242255521441 0.0209177823275 -0.00993051480667 };
call check(wfBi.model $== "AIDS" and maxAbs(wfBi.bestB[1, 1:3]', b1al) < 1e-8 and maxAbs(wfBi.bestB[6, 1:3]', b1be) < 1e-8
    and maxAbs(wfBi.bestB[2:5, 1:3]', b1ga) < 1e-8,
    "Blanciforti86 exogenous iterated AIDS hom=0 via quaidsWorkflowFit (instr = 0): bestB equals micEconAids IL B1 to 1e-8");

/* =================== synthetic: parity with the manual composition =================== */
{ w, intcpt, prices, totexp, instr, trueParams } = _quaidsSyntheticDGP(1000, 204, 1, 1);
aCtl = quaidsControlCreate();
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
aCtl.linear = 1;
aCtl.maxiter = 1;
aCtl.homogenous = 1;

wf = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl);
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
pOut = quaidsPreflight(w, intcpt, prices, totexp, instr, aCtl, 0, 0);
n = qOut.n;
nint = qOut.nint;
m_ = meanc(qOut.intcptFull~prices~totexp);
xPt = m_[1:1+nint]; pPt = m_[1+nint+1:1+nint+n]; tPt = m_[1+nint+n+1];
sOut = quaidsSharesFit(qOut.bestB, qOut.bestV, xPt, pPt, tPt, aCtl);
eOut = quaidsElasFit(qOut.bestB, qOut.bestV, xPt, pPt, tPt, aCtl);
rOut = quaidsRobustFit(qOut, w, prices, totexp, aCtl);
{ bRF, vRF } = quaidsRobustCovariance(qOut, rOut, aCtl);
sROut = quaidsSharesFit(bRF, vRF, xPt, pPt, tPt, aCtl);
eROut = quaidsElasFit(bRF, vRF, xPt, pPt, tPt, aCtl);

call check(wf.postValid == 1 and wf.robustValid == 1 and wf.postRobustValid == 1 and maxAbs(wf.bestB, qOut.bestB) == 0
    and maxAbs(wf.bestV, qOut.bestV) == 0,
    "exogenous workflow: post-estimation valid; bestB/bestV equal a direct exogenous quaidsFit exactly");
call check(wf.model $== qOut.model and wf.n == qOut.n and wf.nobs == qOut.nobs and wf.overidValid == 0 and scalmiss(wf.overidPvf)
    and wf.symValid == qOut.symValid and wf.symStat == qOut.symStat and wf.symDf == qOut.symDf,
    "exogenous workflow: metadata, symmetry summary as quaidsFit; overidentification not applicable (overidValid = 0)");
call check(wf.preflightOk == pOut.ok and wf.preflightErrors == pOut.nErrors and wf.preflightWarnings == pOut.nWarnings
    and wf.preflightIVFstat == pOut.ivFstat and wf.preflightWeakIV == pOut.weakIV,
    "exogenous workflow: preflight summary equals a direct exogenous-mode quaidsPreflight call");
call check(maxAbs(wf.shares, sOut.w) == 0 and maxAbs(wf.sharesSE, sOut.se) == 0 and maxAbs(wf.incomeElas, eOut.er) == 0
    and maxAbs(wf.priceElas, eOut.ep) == 0 and maxAbs(wf.compPriceElas, eOut.epc) == 0,
    "exogenous workflow: shares, income/price/compensated elasticities equal the manual calls exactly");
call check(maxAbs(wf.robustSE, rOut.se) == 0 and maxAbs(wf.robustBestV, vRF) == 0 and maxAbs(wf.sharesRobustSE, sROut.se) == 0
    and maxAbs(wf.incomeElasRobustSE, eROut.ser) == 0 and maxAbs(wf.priceElasRobustSE, eROut.sep) == 0,
    "exogenous workflow: robust SE, expanded robust covariance and robust share/elasticity SE equal the manual calls exactly");
call check(rows(wf.robustB) == 1 + nint + qOut.n1 + 1, "exogenous workflow: robust basis has no u column");
call check(scalmiss(wf.endogRobustStat) and scalmiss(wf.endogRobustPval) and wf.endogRobustReason $== _quaidsEndogRobustWithheld(),
    "exogenous workflow: robust endogeneity Wald missing, endogRobustReason says why (same text as IV mode)");
call check(scalmiss(wf.stabilityStatus) and wf.stabilityLabel $== "NOT-SUPPORTED-EXOGENOUS" and wf.stabilityEstablished == 0,
    "exogenous workflow: stability diagnostic not run (label NOT-SUPPORTED-EXOGENOUS)");

/* "See quaidsEndogeneityFit for the same numbers in one call" -- both modes,
   plain, clustered and weighted */
rndseed 4417;
wt = 0.5 + rndu(rows(w), 1);
cl = ceil(seqa(1, 1, rows(w))/25);
e1 = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aCtl);
call check(e1.mode $== "exogenous" and wf.endogTestValid == e1.testValid and wf.endogTestStat == e1.stat
    and wf.endogTestPval == e1.pval and wf.endogTestDf == e1.df and wf.ivPartialF == e1.weakPartialF
    and wf.ivRobustF == e1.weakRobustF and wf.ivPartialRsq == e1.weakPartialRsq and wf.ivWeak10Size == e1.weakWeak10Size,
    "exogenous workflow: endogeneity test and weak-IV fields equal quaidsEndogeneityFit exactly");
call check(wf.endogTestStat == qOut.endogTestStat and wf.ivPartialF == qOut.ivPartialF and wf.ivPartialRsq == qOut.ivPartialRsq,
    "exogenous workflow: endogeneity test and partial F equal the top-level quaidsFit's qOut fields");
wfc = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, cl, wt);
ec = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aCtl, cl, wt);
wkc = quaidsWeakIVFit(intcpt, prices, totexp, instr, cl, wt);
call check(wfc.endogTestStat == ec.stat and wfc.endogTestPval == ec.pval and wfc.ivRobustF == ec.weakRobustF
    and ec.weakRobustType $== "CR1" and abs(wfc.ivRobustF - wkc.robustF) < 1e-12*wkc.robustF
    and abs(wfc.ivPartialF - wkc.partialF) < 1e-12*wkc.partialF,
    "exogenous workflow, clusterId + weight: test equals quaidsEndogeneityFit; ivRobustF is CR1 and equals quaidsWeakIVFit");
aCtlIV = quaidsSetExpenditureMode(aCtl, "iv");
wfIV = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtlIV, cl, wt);
eIV = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aCtlIV, cl, wt);
call check(wfIV.expenditureMode $== "iv" and eIV.mode $== "iv" and wfIV.endogTestStat == eIV.stat
    and wfIV.ivRobustF == eIV.weakRobustF and wfIV.ivPartialF == eIV.weakPartialF,
    "IV-mode workflow, clusterId + weight: test and weak-IV fields equal quaidsEndogeneityFit exactly");
call check(abs(wfc.endogTestStat - wfIV.endogTestStat) < 1e-10*wfIV.endogTestStat,
    "LA-AIDS: exogenous workflow's auxiliary-fit test equals the IV-mode workflow's own test (no start value)");

/* estimator weight in exogenous mode */
wfW = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, 0, wt);
qW = quaidsFit(w, intcpt, prices, totexp, instr, aCtl, wt);
rW = quaidsRobustFit(qW, w, prices, totexp, aCtl, 0, wt);
wkW = quaidsWeakIVFit(intcpt, prices, totexp, instr, 0, wt);
call check(wfW.weighted == 1 and maxAbs(wfW.bestB, qW.bestB) == 0 and maxAbs(wfW.robustSE, rW.se) == 0
    and maxAbs(wfW.bestB, wf.bestB) > 1e-6,
    "exogenous workflow with an estimator weight: equals weighted quaidsFit/quaidsRobustFit exactly (and differs from unweighted)");
call check(wfW.endogTestStat == qW.endogTestStat and abs(wfW.ivPartialF - wkW.partialF) < 1e-12*wkW.partialF
    and abs(wfW.ivRobustF - wkW.robustF) < 1e-12*wkW.robustF,
    "exogenous weighted workflow: test equals weighted quaidsFit's endogTestStat; weak-IV equals weighted quaidsWeakIVFit (HC1)");

/* no instruments */
wf0 = quaidsWorkflowFit(w, intcpt, prices, totexp, 0, aCtl);
p0 = quaidsPreflight(w, intcpt, prices, totexp, 0, aCtl, 0, 0);
call check(wf0.endogTestValid == 0 and scalmiss(wf0.endogTestStat) and scalmiss(wf0.endogTestPval) and scalmiss(wf0.endogTestReject05)
    and scalmiss(wf0.ivPartialF) and scalmiss(wf0.ivRobustF) and scalmiss(wf0.ivPartialRsq) and scalmiss(wf0.ivWeak10Size),
    "exogenous workflow with instr = 0: endogeneity and weak-IV fields missing");
call check(wf0.postValid == 1 and maxAbs(wf0.bestB, wf.bestB) == 0 and maxAbs(wf0.robustSE, wf.robustSE) == 0
    and maxAbs(wf0.shares, wf.shares) == 0,
    "exogenous workflow with instr = 0: same estimates, robust SE and shares as with instruments (instruments not used in estimation)");
call check(wf0.preflightIVValid == 0 and p0.ivDiagnosticsValid == 0 and wf0.preflightWarnings == p0.nWarnings
    and p0.nWarnings >= 1,
    "exogenous workflow with instr = 0: preflight IV checks skipped, warning counted (equals quaidsPreflight)");

/* QUAIDS, homogenous = 0: quadratic summary */
aCtlQ = quaidsControlCreate();
aCtlQ = quaidsSetExpenditureMode(aCtlQ, "exogenous");
aCtlQ.linear = 0; aCtlQ.maxiter = 100; aCtlQ.homogenous = 0; aCtlQ.err = 1e-6;
wfQ = quaidsWorkflowFit(w, intcpt, prices, totexp, 0, aCtlQ);
qQ = quaidsFit(w, intcpt, prices, totexp, 0, aCtlQ);
{ stQ, pvQ, dfQ } = quaidsQuadraticTest(qQ);
call check(wfQ.model $== "QUAIDS" and wfQ.quadraticValid == 1 and wfQ.quadraticStat == stQ and wfQ.quadraticPval == pvQ
    and wfQ.quadraticDf == dfQ and maxAbs(wfQ.bestB, qQ.bestB) == 0 and wfQ.postValid == (qQ.converged == 1),
    "exogenous QUAIDS hom=0 workflow: quadratic summary equals quaidsQuadraticTest on the exogenous fit");

/* =================== scenario workflow =================== */
pPt1 = pPt;
pPt1[1] = pPt1[1] + ln(1.05);
wfS = quaidsWorkflowScenarioFit(w, intcpt, prices, totexp, instr, aCtl, xPt, pPt, pPt1, tPt);
wel = quaidsWelfareFit(qOut.bestB, qOut.bestV, xPt, pPt, pPt1, tPt, aCtl);
welR = quaidsWelfareFit(bRF, vRF, xPt, pPt, pPt1, tPt, aCtl);
call check(wfS.welfareValid == 1 and wfS.cv == wel.cv and wfS.ev == wel.ev and wfS.seCV == wel.seCV and wfS.seEV == wel.seEV,
    "exogenous scenario workflow: CV/EV and their SE equal quaidsWelfareFit on the exogenous fit exactly");
call check(wfS.welfareRobustValid == 1 and wfS.seCVRobust == welR.seCV and wfS.seEVRobust == welR.seEV,
    "exogenous scenario workflow: robust welfare SE equal quaidsWelfareFit on the expanded robust covariance");
call check(wfS.expenditureMode $== "exogenous" and wfS.endogTestStat == wf.endogTestStat and wfS.ivPartialF == wf.ivPartialF
    and wfS.ivRobustF == wf.ivRobustF and scalmiss(wfS.endogRobustStat),
    "exogenous scenario workflow: same endogeneity and weak-IV fields as quaidsWorkflowFit");
wfS0 = quaidsWorkflowScenarioFit(w, intcpt, prices, totexp, 0, aCtl, xPt, pPt, pPt1, tPt);
call check(wfS0.welfareValid == 1 and wfS0.cv == wel.cv and wfS0.endogTestValid == 0 and scalmiss(wfS0.ivPartialF),
    "exogenous scenario workflow with instr = 0: same CV, no test, no weak-IV fields");

/* =================== one warning per call =================== */
output file = exog_wf_probe1.txt reset;
wfP = quaidsWorkflowFit(w, intcpt, prices, totexp, 0, aCtl);
output off;
output file = exog_wf_probe2.txt reset;
wfP = quaidsWorkflowScenarioFit(w, intcpt, prices, totexp, instr, aCtl, xPt, pPt, pPt1, tPt);
output off;
output file = exog_wf_probe3.txt reset;
wfP = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, cl, wt);
output off;
output file = exog_wf_probe4.txt reset;
wfP = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtlIV);
output off;
c1 = countInFile("exog_wf_probe1.txt", warnTxt);
c1u = countInFile("exog_wf_probe1.txt", "exogeneity is UNTESTED");
c2 = countInFile("exog_wf_probe2.txt", warnTxt);
c2t = countInFile("exog_wf_probe2.txt", "Endogeneity test: chi2(");
c3 = countInFile("exog_wf_probe3.txt", warnTxt);
c4 = countInFile("exog_wf_probe4.txt", "WARNING");
call deleteFile("exog_wf_probe1.txt"); call deleteFile("exog_wf_probe2.txt");
call deleteFile("exog_wf_probe3.txt"); call deleteFile("exog_wf_probe4.txt");
print "warnings: workflow instr=0 " c1 " scenario " c2 " clustered+weighted " c3 " IV mode " c4;
call check(c1 == 1 and c1u == 1, "quaidsWorkflowFit, exogenous, instr = 0: exactly one warning, saying exogeneity is untested");
call check(c2 == 1 and c2t == 1, "quaidsWorkflowScenarioFit, exogenous: exactly one warning per call, reporting the test");
call check(c3 == 1, "quaidsWorkflowFit, exogenous, clusterId + weight: exactly one warning per call");
call check(c4 == 0, "quaidsWorkflowFit in IV mode prints no warning");

print;
print "-----------------------------------------------------------";
if nfail == 0;
    print ftos(ncheck, "EXOGENOUS WORKFLOW TEST: ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print ftos(nfail, "EXOGENOUS WORKFLOW TEST: %*.*lf CHECKS FAILED", 1, 0);;
    print ftos(ncheck, " (of %*.*lf total)", 1, 0);
endif;
print "-----------------------------------------------------------";
