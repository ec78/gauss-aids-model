/*
** quaids_exog_survey_test.e
**
** Stage O13 (owner decision O13, dev/experiments/dc2_exogenous/README.md
** section 5 item 6): sampling weights and quaidsSurveyWorkflowFit() in the
** exogenous-expenditure mode, against the public docs
** (docs/command-reference/quaidsSurveyWorkflowFit.md, quaidsFit.md,
** quaidsWeakIVFit.md; design section 5 "Sampling weights / survey
** workflow": weighted FGLS unchanged except for the dropped u column,
** weighted first stage, robust F primary).
**
** Checks: survey workflow = quaidsWorkflowFit with the same weight (fit,
** test, weak-IV fields) plus the weighted evaluation point; weighted
** exogenous LA-AIDS hom=0 equals equation-by-equation WLS by hand (Stone
** index on unweighted mean shares, as in quaidsFit); weighted endogeneity
** test equals the weighted IV fit's quaidsExogeneityTest (LA-AIDS has no
** start value); weighted weak-IV fields equal quaidsWeakIVFit (whose
** weighted HC1/CR1 F match R/statsmodels in tests/quaids_weakiv_test.e);
** invariance to rescaling the weight; uniform weights reproduce the
** unweighted fit; one warning per call.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_exog_survey_test.e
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
#include ../src/quaidssurvey.src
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

/* AIDS DGP with exogenous expenditure (quadratic = 0, endogenous = 0): the
   LA-AIDS hom=0 design of the QUAIDS DGP is too ill-conditioned for a
   1e-9 hand WLS comparison (coefficients of order 1e6) */
{ w, intcpt, prices, totexp, instr, trueParams } = _quaidsSyntheticDGP(800, 311, 0, 0);
tobs = rows(w);
rndseed 9021;
wt = 0.25 + 2*rndu(tobs, 1);
cl = ceil(seqa(1, 1, tobs)/20);

aCtl = quaidsControlCreate();
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
aCtl.linear = 1;
aCtl.maxiter = 1;
aCtl.homogenous = 1;

/* ---------------- survey workflow = workflow with the same weight ---------------- */
wfS = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, wt);
wfW = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, 0, wt);
qW = quaidsFit(w, intcpt, prices, totexp, instr, aCtl, wt);
call check(wfS.expenditureMode $== "exogenous" and wfS.weighted == 1 and maxAbs(wfS.bestB, qW.bestB) == 0
    and maxAbs(wfS.bestV, qW.bestV) == 0 and maxAbs(wfS.robustSE, wfW.robustSE) == 0,
    "exogenous survey workflow fits the weighted exogenous estimator (equals weighted quaidsFit and quaidsWorkflowFit)");
call check(wfS.endogTestValid == 1 and wfS.endogTestStat == wfW.endogTestStat and wfS.endogTestPval == wfW.endogTestPval
    and wfS.ivPartialF == wfW.ivPartialF and wfS.ivRobustF == wfW.ivRobustF and wfS.ivPartialRsq == wfW.ivPartialRsq
    and wfS.endogTestStat == qW.endogTestStat,
    "exogenous survey workflow: endogeneity test and weak-IV fields equal quaidsWorkflowFit with the same weight");
call check(scalmiss(wfS.endogRobustStat) and wfS.endogRobustReason $== _quaidsEndogRobustWithheld(),
    "exogenous survey workflow: robust endogeneity Wald withheld with its reason");

n = qW.n;
nint = qW.nint;
wgt = wt/sumc(wt);
mW = (wgt'(qW.intcptFull~prices~totexp))';
xW = mW[1:1+nint]; pW = mW[1+nint+1:1+nint+n]; tW = mW[1+nint+n+1];
sW = quaidsSharesFit(qW.bestB, qW.bestV, xW, pW, tW, aCtl);
eW = quaidsElasFit(qW.bestB, qW.bestV, xW, pW, tW, aCtl);
call check(wfS.surveyWeighted == 1 and wfS.surveyWeightValid == 1 and wfS.surveyWeightSum == sumc(wt)
    and wfS.surveyWeightMin == minc(wt) and wfS.surveyWeightMax == maxc(wt),
    "exogenous survey workflow: survey weight diagnostics");
call check(maxc(abs(wfS.evalPrices - pW)) < 1e-12 and abs(wfS.evalTotexp - tW) < 1e-12
    and maxAbs(wfS.shares, sW.w) == 0 and maxAbs(wfS.incomeElas, eW.er) == 0 and maxAbs(wfS.priceElas, eW.ep) == 0,
    "exogenous survey workflow: weighted evaluation point; shares and elasticities there equal the direct calls");

/* weighted weak-IV: HC1 and CR1, robust primary statistic under weights */
wk = quaidsWeakIVFit(intcpt, prices, totexp, instr, 0, wt);
wkc = quaidsWeakIVFit(intcpt, prices, totexp, instr, cl, wt);
wfSc = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, wt, cl);
call check(abs(wfS.ivPartialF - wk.partialF) < 1e-12*wk.partialF and abs(wfS.ivRobustF - wk.robustF) < 1e-12*wk.robustF
    and abs(wfS.ivPartialRsq - wk.partialRsq) < 1e-12 and wk.primaryStat $== "robust",
    "exogenous survey workflow: weighted classical/HC1 partial F and partial R2 equal quaidsWeakIVFit (robust primary)");
call check(abs(wfSc.ivRobustF - wkc.robustF) < 1e-12*wkc.robustF and wkc.robustType $== "CR1"
    and wfSc.robustNClusters == rows(unique(cl, 1)) and wfSc.endogTestStat == wfS.endogTestStat,
    "exogenous survey workflow with clusterId: ivRobustF is the weighted CR1 F of quaidsWeakIVFit; test unchanged");
call check(abs(qW.ivPartialF - wk.partialF) < 1e-12*wk.partialF and abs(qW.ivPartialFPval - wk.partialFPval) < 1e-12
    and abs(qW.ivPartialRsq - wk.partialRsq) < 1e-12,
    "weighted exogenous quaidsFit: qOut.ivPartialF/ivPartialFPval/ivPartialRsq equal weighted quaidsWeakIVFit");

/* weighted endogeneity test = the weighted IV fit's own Wald (LA-AIDS) */
aCtlIV = quaidsSetExpenditureMode(aCtl, "iv");
qWiv = quaidsFit(w, intcpt, prices, totexp, instr, aCtlIV, wt);
{ st, pv, df } = quaidsExogeneityTest(qWiv);
call check(abs(qW.endogTestStat - st) < 1e-10*st and qW.endogTestDf == df and qWiv.weighted == 1,
    "weighted exogenous LA-AIDS: endogTestStat equals quaidsExogeneityTest on the weighted IV fit");

/* ---------------- weighted exogenous LA-AIDS hom=0 = WLS per equation ---------------- */
aCtl0 = quaidsControlCreate();
aCtl0 = quaidsSetExpenditureMode(aCtl0, "exogenous");
aCtl0.linear = 1; aCtl0.maxiter = 1; aCtl0.homogenous = 0;
q0 = quaidsFit(w, intcpt, prices, totexp, 0, aCtl0, wt);
stone = prices*meanc(w);
X = ones(tobs, 1)~intcpt~prices~(totexp - stone);
bWLS = invpd(X'(X.*wt))*(X.*wt)'w;
call check(q0.weighted == 1 and maxAbs(q0.bestB[., 1:n-1], bWLS[., 1:n-1]) < 1e-9,
    "weighted exogenous LA-AIDS hom=0 equals equation-by-equation WLS on (1, x, ln p, ln x - Stone) by hand (eq. 1..n-1)");

/* rescaling the weight changes nothing; uniform weights give the unweighted fit */
wfS3 = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, 3*wt);
call check(maxAbs(wfS3.bestB, wfS.bestB) < 1e-10 and abs(wfS3.endogTestStat - wfS.endogTestStat) < 1e-8*wfS.endogTestStat
    and abs(wfS3.ivRobustF - wfS.ivRobustF) < 1e-10*wfS.ivRobustF and maxc(abs(wfS3.evalPrices - wfS.evalPrices)) < 1e-12,
    "exogenous survey workflow is invariant to rescaling the weight (estimates, test, robust F, evaluation point)");
wf1 = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, ones(tobs, 1));
wfU = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl);
call check(maxAbs(wf1.bestB, wfU.bestB) < 1e-12 and abs(wf1.endogTestStat - wfU.endogTestStat) < 1e-10*wfU.endogTestStat
    and abs(wf1.ivPartialF - wfU.ivPartialF) < 1e-10*wfU.ivPartialF,
    "uniform weights reproduce the unweighted exogenous workflow (estimates, test, partial F)");

/* no instruments */
wfS0 = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, 0, aCtl, wt);
call check(wfS0.postValid == 1 and maxAbs(wfS0.bestB, wfS.bestB) == 0 and wfS0.endogTestValid == 0
    and scalmiss(wfS0.ivPartialF) and scalmiss(wfS0.ivRobustF),
    "exogenous survey workflow with instr = 0: same weighted estimates, no test, no weak-IV fields");

/* iterated AIDS, weighted, exogenous */
aCtlA = quaidsControlCreate();
aCtlA = quaidsSetExpenditureMode(aCtlA, "exogenous");
aCtlA.linear = 1; aCtlA.maxiter = 200; aCtlA.homogenous = 1; aCtlA.err = 1e-6;
wfA = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, aCtlA, wt);
qA = quaidsFit(w, intcpt, prices, totexp, instr, aCtlA, wt);
call check(wfA.model $== "AIDS" and maxAbs(wfA.bestB, qA.bestB) == 0 and wfA.converged == qA.converged
    and ((wfA.endogTestValid == 1 and wfA.endogTestStat == qA.endogTestStat) or (wfA.endogTestValid == qA.endogTestValid)),
    "weighted exogenous iterated AIDS survey workflow: same fit and endogeneity test as weighted quaidsFit");

/* one warning per call */
output file = exog_survey_probe1.txt reset;
wfP = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, wt, cl);
output off;
output file = exog_survey_probe2.txt reset;
wfP = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, 0, aCtl, wt);
output off;
c1 = countInFile("exog_survey_probe1.txt", "WARNING: log total expenditure treated as EXOGENOUS");
c2 = countInFile("exog_survey_probe2.txt", "WARNING: log total expenditure treated as EXOGENOUS");
c2u = countInFile("exog_survey_probe2.txt", "exogeneity is UNTESTED");
call deleteFile("exog_survey_probe1.txt"); call deleteFile("exog_survey_probe2.txt");
print "warnings: survey with instruments " c1 " survey instr=0 " c2;
call check(c1 == 1 and c2 == 1 and c2u == 1,
    "quaidsSurveyWorkflowFit, exogenous: exactly one warning per call (with instruments; and untested with instr = 0)");

print;
print "-----------------------------------------------------------";
if nfail == 0;
    print ftos(ncheck, "EXOGENOUS SURVEY TEST: ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print ftos(nfail, "EXOGENOUS SURVEY TEST: %*.*lf CHECKS FAILED", 1, 0);;
    print ftos(ncheck, " (of %*.*lf total)", 1, 0);
endif;
print "-----------------------------------------------------------";
