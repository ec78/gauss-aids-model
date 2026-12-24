/*
** quaids_scenario_recovery_test.e
**
** D-C4.3 check K5 (dev/SCENARIO_ENGINE_DESIGN.md section 7.1): recovery
** on the noisy fixture. Shares are generated on the 2000 fixture
** households from the known true parameters (LA-AIDS data with the Stone
** index of quaidsFit(), and QUAIDS data with the translog index), noise
** sd 0.02, expenditure exogenous and instrumented by a strong valid
** instrument; quaidsFit() is run in IV mode with the survey weights.
**
** Tolerance, fixed before the first run from the fixture's own parameter
** SEs (not tuned after seeing results): for each of the 10 weighted
** expenditure deciles and the All row, the mean CV and the CV loss ratio
** (ratio of totals) computed from the estimated coefficients must lie
** within 4 seParam (delta method, bestV, households and weights fixed) of
** the same statistic computed from the true coefficients. LA-AIDS is
** evaluated at aCtl.alpha0 = 0, the scale of Stone-index coefficients (see
** quaidsScenarioFixture()). Seeds 501
** (LA-AIDS) and 502 (QUAIDS), scenarios S2 (mixed price change) and S3
** (ad valorem). A QUAIDS fit that does not converge fails the test (the
** estimator is Experimental; the failure would be reported, not hidden).
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_scenario_recovery_test.e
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
#include ../src/quaidsreplicate.src
#include ../src/quaidsscenario.src
#include quaidsscenariofixtures.src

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

struct quaidsControl aC;
struct quaidsSurveyDesign des;
struct quaidsScenario sc;

hh = _qsfHouseholds();
s = hh[., 6];
des = _qsfDesign(hh);
grp = quaidsWeightedQuantileGroups(hh[., 13], s, 10);
tolK = 4;

m = 1;
do while m <= 2;
    aC = quaidsControlCreate();
    aC.alpha0 = _qsfAlpha0();
    if m == 1;
        aC.alpha0 = 0;
        aC.linear = 1;
        aC.maxiter = 1;
        { w, zi, pr, tx, instr, bT } = quaidsScenarioFixture(1, .02, 501);
    else;
        aC.linear = 0;
        aC.maxiter = 100;
        { w, zi, pr, tx, instr, bT } = quaidsScenarioFixture(2, .02, 502);
    endif;
    q = quaidsFit(w, zi, pr, tx, instr, aC, s);
    call check(q.converged == 1, "K5 " $+ q.model $+ ": fit on the noisy fixture converged");
    k = 2;
    do while k <= 3;
        sc = _qsfScenario(k, hh);
        incE = quaidsWelfareIncidenceFit(q.bestB, q.bestV, zi, pr, sc, tx, aC, des, grp);
        incT = quaidsWelfareIncidence(quaidsHouseholdWelfareFit(bT, zi, pr, sc, tx, aC), des, grp);
        zM = abs(incE.cv[., 2] - incT.cv[., 2])./incE.cvSeParam[., 2];
        zR = abs(incE.cv[., 3] - incT.cv[., 3])./incE.cvSeParam[., 3];
        print "" $+ "   " $+ q.model $+ " S" $+ ftos(k, "%*.*lf", 1, 0) $+ ": max |est - true|/seParam over deciles and All -- mean CV " $+ ftos(maxc(zM), "%*.*lf", 1, 2) $+ ", loss ratio " $+ ftos(maxc(zR), "%*.*lf", 1, 2) $+ "; All-row mean CV est/true " $+ ftos(incE.cv[11, 2], "%*.*lf", 1, 3) $+ "/" $+ ftos(incT.cv[11, 2], "%*.*lf", 1, 3);
        call check(_qsAllFinite(zM~zR) and maxc(zM) <= tolK and maxc(zR) <= tolK, "K5 " $+ q.model $+ " S" $+ ftos(k, "%*.*lf", 1, 0) $+ ": decile and overall mean CV and loss ratio within 4 seParam of the true-parameter values");
        k = k + 1;
    endo;
    m = m + 1;
endo;

print;
if nfail == 0;
    print "" $+ "ALL " $+ ftos(ncheck, "%*.*lf", 1, 0) $+ " CHECKS PASSED";
else;
    print "" $+ ftos(nfail, "%*.*lf", 1, 0) $+ " CHECKS FAILED";
endif;
