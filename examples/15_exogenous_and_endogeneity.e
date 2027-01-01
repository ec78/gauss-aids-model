/*
** 15_exogenous_and_endogeneity.e
**
** Log total expenditure is instrumented by default (the control-function
** IV estimator). This example shows the three pieces that sit around that
** default:
**
**   1. weak-instrument reporting for the first stage of log total
**      expenditure (quaidsWeakIVFit / printQuaidsWeakIV);
**   2. the expenditure-endogeneity test, a system control-function
**      Durbin-Wu-Hausman Wald test on the u coefficients of an IV fit
**      (quaidsExogeneityTest, or the one-call bundle quaidsEndogeneityFit /
**      printQuaidsEndogeneity);
**   3. the opt-in exogenous-expenditure mode
**      (quaidsSetExpenditureMode(aCtl, "exogenous")), which drops the
**      control function. It always prints a warning that cannot be
**      switched off, and reports the endogeneity test from an auxiliary
**      IV fit when instruments are supplied.
**
** Exogenous mode is Experimental. Use it for like-for-like comparisons
** with software that does not instrument expenditure (for example R
** micEconAids without instNames), or when the endogeneity test does not
** reject with adequate instruments. It is not a way to get a fit to
** converge or to get nicer numbers. See docs/USAGE_GUIDE.md,
** "Instrumental Variables (default) and Exogenous Mode".
**
** LA-AIDS (aCtl.linear = 1 and aCtl.maxiter = 1) is used throughout so the example is quick
** and has no convergence question; the same calls work for iterated AIDS
** and QUAIDS (both Experimental).
**
** Run from the examples/ directory:
**   tgauss -b -x 15_exogenous_and_endogeneity.e
*/

new;
library quaids;
#include example_data.src

/* quaidsExampleData() simulates log total expenditure that is genuinely
   endogenous (its first-stage error also enters the share equations), with
   one excluded instrument. That instrument is very strong (partial F in
   the millions, partial R-squared near 1), so the weak-IV values printed
   below are not typical of real data. */
{ w, intcpt, prices, totexp, instr } = quaidsExampleData(3000, 204);

aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;          // LA-AIDS: one step, no iteration
aCtl = quaidsSetHomogeneity(aCtl, 1);

/* ---------------------------------------------------------------------
** 1. Weak-instrument statistics, from the data alone (no share fit).
** --------------------------------------------------------------------- */

ivOut = quaidsWeakIVFit(intcpt, prices, totexp, instr);
call printQuaidsWeakIV(ivOut);

/* ---------------------------------------------------------------------
** 2. The default IV fit and its endogeneity test.
**
** quaidsFit() in IV mode prints nothing and is unchanged by this
** feature. quaidsExogeneityTest() reads the u coefficients of qOut.bestB
** and their block of qOut.bestV.
** --------------------------------------------------------------------- */

print "Expenditure mode of aCtl: " $+ quaidsGetExpenditureMode(aCtl);
qIV = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
{ stat, pval, df } = quaidsExogeneityTest(qIV);
print "IV fit, endogeneity test (H0: expenditure exogenous):";
print "  chi2(" $+ ftos(df, "%*.*lf", 1, 0) $+ ") = " $+ ftos(stat, "%*.*lf", 1, 3)
    $+ ", p = " $+ ftos(pval, "%*.*lf", 1, 4);
print "";

/* The same test plus the weak-IV block in one call. clusterId (here not
   given) would switch the robust partial F from HC1 to CR1. The robust
   Wald version of the endogeneity test is not reported in this release;
   eOut.robustReason says why. */
eOut = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aCtl);
call printQuaidsEndogeneity(eOut);

/* ---------------------------------------------------------------------
** 3. Exogenous mode.
**
** With instruments: the share system is fitted without the control
** function (qEx.nu = 0, no u row in qEx.bestB). quaidsFit() prints the
** warning, which includes the endogeneity test from an auxiliary IV fit,
** and stores the test in qEx.endogTest*.
** --------------------------------------------------------------------- */

aCtlEx = quaidsSetExpenditureMode(aCtl, "exogenous");
print "Expenditure mode of aCtlEx: " $+ quaidsGetExpenditureMode(aCtlEx);
qEx = quaidsFit(w, intcpt, prices, totexp, instr, aCtlEx);

print "Exogenous fit: exogenous =" qEx.exogenous "  nu =" qEx.nu;
print "  rows of bestB (IV fit, exogenous fit):" rows(qIV.bestB) rows(qEx.bestB);
if qEx.endogTestValid == 1;
    print "  endogeneity test from the auxiliary IV fit: chi2(" $+ ftos(qEx.endogTestDf, "%*.*lf", 1, 0)
        $+ ") = " $+ ftos(qEx.endogTestStat, "%*.*lf", 1, 3) $+ ", p = " $+ ftos(qEx.endogTestPval, "%*.*lf", 1, 4);
else;
    print "  endogeneity test unavailable: " $+ qEx.endogTestReason;
endif;
print "  first-stage partial F:" qEx.ivPartialF;

/* printQuaids() puts the same warning banner at the top of the report. */
call printQuaids(qEx);

/* Without instruments (instr = 0, allowed only in exogenous mode), the
   warning says exogeneity is UNTESTED. This is what a like-for-like
   comparison with an exogenous-expenditure reference needs. */
qEx0 = quaidsFit(w, intcpt, prices, totexp, 0, aCtlEx);
print "Exogenous fit without instruments: ninst =" qEx0.ninst;
print "  endogTestReason: " $+ qEx0.endogTestReason;
print "";

/* ---------------------------------------------------------------------
** 4. The workflow helpers report the test and weak-IV summary by default,
**    in both modes (one warning per call in exogenous mode).
** --------------------------------------------------------------------- */

wfOut = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl);
print "quaidsWorkflowFit, mode " $+ wfOut.expenditureMode $+ ":";
print "  endogTestStat, endogTestPval, reject at 5%:" wfOut.endogTestStat wfOut.endogTestPval wfOut.endogTestReject05;
print "  ivPartialF, ivRobustF, ivPartialRsq, weak at 10% size:" wfOut.ivPartialF wfOut.ivRobustF wfOut.ivPartialRsq wfOut.ivWeak10Size;
print "  robust endogeneity Wald: " $+ wfOut.endogRobustReason;

/* The same call in exogenous mode: one warning for the whole call, and the
   test comes from the auxiliary IV fit. */
wfOutEx = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtlEx);
print "quaidsWorkflowFit, mode " $+ wfOutEx.expenditureMode $+ ":";
print "  endogTestStat, endogTestPval:" wfOutEx.endogTestStat wfOutEx.endogTestPval;

/* How to read the output:
   - A small p-value rejects exogeneity: keep the default IV estimator.
   - A large p-value does not prove exogeneity (the test can have low
     power, especially with weak instruments). Check the partial F first.
   - Stock-Yogo values are guidance only: they are derived for linear 2SLS
     with homoskedastic errors, not for this control-function system. */
