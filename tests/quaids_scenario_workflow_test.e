/*
** quaids_scenario_workflow_test.e
**
** D-C4.3 (dev/SCENARIO_ENGINE_DESIGN.md sections 4.4 and 4.6):
**   quaidsScenarioWorkflowFit end to end (LA-AIDS and QUAIDS, IV and
**   exogenous mode): the fit, household welfare and incidence equal the
**   same steps run by hand; seParam from bestV and from the robust
**   covariance; tier and stability echo; printing runs. (The refusal of a
**   non-converged fit is guard_error_cases/scenario_workflow_nonconverged.e.)
**   quaidsScenarioCompare: struct array in and out (design risk R7), each
**   element equal to quaidsWelfareIncidenceFit() for that scenario;
**   printQuaidsScenarioCompare runs.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_scenario_workflow_test.e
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

struct quaidsControl aL;
struct quaidsControl aQ;
struct quaidsControl aX;
struct quaidsSurveyDesign des;
struct quaidsScenario sc;
struct quaidsScenario scList;
struct quaidsIncidenceOut incArr;
struct quaidsIncidenceOut one;

hh = _qsfHouseholds();
H = rows(hh);
s = hh[., 6];
des = _qsfDesign(hh);
grp = quaidsWeightedQuantileGroups(hh[., 13], s, 5);
sc = _qsfScenario(3, hh);

aL = quaidsControlCreate();
aL.alpha0 = 0;
aL.linear = 1;
aL.maxiter = 1;

print "--- LA-AIDS workflow, IV mode ---";
{ w, zi, pr, tx, instr, bT } = quaidsScenarioFixture(1, .02, 31);
scOut = quaidsScenarioWorkflowFit(w, zi, pr, tx, instr, aL, sc, des, grp);
q = quaidsFit(w, zi, pr, tx, instr, aL, s);
call check(scOut.converged == 1 and scOut.postValid == 1 and scOut.model $== "LA-AIDS" and scOut.tier $== "Stable" and scOut.expenditureMode $== "iv", "workflow: converged LA-AIDS fit, tier Stable, IV mode");
call check(maxc(maxc(abs(scOut.bestB - q.bestB))) < 1e-12 and maxc(maxc(abs(scOut.bestV - q.bestV))) < 1e-12, "workflow fit equals quaidsFit() with des.weight as the estimator weight");
hwH = quaidsHouseholdWelfareFit(q.bestB, zi, pr, sc, tx, aL);
call check(maxc(abs(scOut.hw.cv - hwH.cv)) < 1e-10 and scOut.hw.nobs == H, "workflow household welfare equals the hand-run steps on the estimation sample");
incH = quaidsWelfareIncidenceFit(q.bestB, q.bestV, zi, pr, sc, tx, aL, des, grp);
call check(maxc(maxc(abs(scOut.inc.cv - incH.cv)./abs(incH.cv))) < 1e-10 and maxc(maxc(abs(scOut.inc.cvSeParam - incH.cvSeParam)./incH.cvSeParam)) < 1e-6 and scOut.inc.seParamSource $== "bestV", "workflow incidence (seParam from bestV) equals quaidsWelfareIncidenceFit()");
call check(scOut.robustValid == 1 and scOut.incRobust.seParamSource $== "robust" and _qsAllFinite(scOut.incRobust.cvSeParam) and maxc(maxc(abs(scOut.incRobust.cv - scOut.inc.cv))) == 0, "robust seParam attached (same points, robust source)");
wfR = quaidsWorkflowFit(w, zi, pr, tx, instr, aL, 0, s);
incR = quaidsWelfareIncidenceFit(wfR.robustBestB, wfR.robustBestV, zi, pr, sc, tx, aL, des, grp, vSource="robust");
call check(maxc(maxc(abs(scOut.incRobust.cvSeParam - incR.cvSeParam)./incR.cvSeParam)) < 1e-6, "robust seParam equals quaidsWelfareIncidenceFit() on quaidsWorkflowFit()'s robust covariance");
call check(scOut.stabilityLabel $== wfR.stabilityLabel, "stability label echoed from quaidsWorkflowFit()");
call check(maxc(maxc(abs(scOut.inc.cvSeDesign - scOut.incRobust.cvSeDesign))) == 0, "seDesign does not depend on the parameter covariance");
clus = hh[., 3];
scOutC = quaidsScenarioWorkflowFit(w, zi, pr, tx, instr, aL, sc, des, grp, clusterId=clus);
call check(scOutC.robustValid == 1 and maxc(maxc(abs(scOutC.incRobust.cvSeParam - scOut.incRobust.cvSeParam))) > 0, "clusterId changes the robust seParam (cluster-robust covariance)");
call printQuaidsScenarioWorkflow(scOut);
call check(1, "printQuaidsScenarioWorkflow runs (LA-AIDS)");

print "--- exogenous mode ---";
aX = quaidsSetExpenditureMode(aL, "exogenous");
scOutX = quaidsScenarioWorkflowFit(w, zi, pr, tx, instr, aX, sc, des, grp);
call check(scOutX.expenditureMode $== "exogenous" and rows(scOutX.bestB) == 8 and _qsAllFinite(scOutX.inc.cv~scOutX.inc.cvSeParam), "T9: exogenous-mode workflow (no u row)");

print "--- QUAIDS workflow ---";
{ wq, ziq, prq, txq, instrq, bTq } = quaidsScenarioFixture(2, .01, 32);
aQ = aL;
aQ.linear = 0;
aQ.maxiter = 100;
aQ.alpha0 = _qsfAlpha0();
scOutQ = quaidsScenarioWorkflowFit(wq, ziq, prq, txq, instrq, aQ, _qsfScenario(1, hh), des, grp);
call check(scOutQ.model $== "QUAIDS" and scOutQ.tier $== "Experimental" and scOutQ.converged == 1, "QUAIDS workflow: converged, tier Experimental");
call printQuaidsScenarioWorkflow(scOutQ);
call check(1, "printQuaidsScenarioWorkflow runs (QUAIDS, Experimental banner)");

print "--- quaidsScenarioCompare (struct arrays) ---";
scList = _qsfScenario(1, hh) | _qsfScenario(3, hh);
scList = scList | _qsfScenario(4, hh);
call check(rows(scList) == 3 and scList[2].kind $== "advalorem", "a struct array of scenarios is built by vertical concatenation");
incArr = quaidsScenarioCompare(q.bestB, q.bestV, zi, pr, tx, aL, scList, des, grp);
call check(rows(incArr) == 3, "quaidsScenarioCompare returns one incidence struct per scenario");
okC = 1;
i = 1;
do while i <= 3;
    one = quaidsWelfareIncidenceFit(q.bestB, q.bestV, zi, pr, scList[i], tx, aL, des, grp);
    okC = okC and incArr[i].scenarioName $== scList[i].name and maxc(maxc(abs(incArr[i].cv - one.cv))) == 0 and maxc(maxc(abs(incArr[i].cvSeParam - one.cvSeParam))) == 0;
    i = i + 1;
endo;
call check(okC, "each element equals quaidsWelfareIncidenceFit() for that scenario");
call printQuaidsScenarioCompare(incArr);
call check(1, "printQuaidsScenarioCompare runs");

print;
if nfail == 0;
    print "" $+ "ALL " $+ ftos(ncheck, "%*.*lf", 1, 0) $+ " CHECKS PASSED";
else;
    print "" $+ ftos(nfail, "%*.*lf", 1, 0) $+ " CHECKS FAILED";
endif;
