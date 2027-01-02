/*
** quaids_stage_e_test.e
**
** Stage E (fresh-user audit, 0.8.0 renames and signature changes). For
** every deprecated name, control member and signature: the old spelling
** gives exactly the result of the new one, and its notice is printed once
** per session (the first two calls of each deprecated name are captured
** together, before anything else calls them). Also: quaidsControlCreate()
** keeps the 0.x defaults, prints nothing and still works without
** parentheses; quaidsSetModel() sets the model; the control name fields
** (quaidsSetControlNames) label the fit without changing it; the
** quaidsEndogOut aligned names hold the old fields' values; the scenario
** workflow without clusterId= is the HC1 fit it was, with a one-time note
** when des.psu is set.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_stage_e_test.e
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidsstability.src
#include ../src/quaidsformula.src
#include ../src/quaidstests.src
#include ../src/quaidswelfare.src
#include ../src/quaidsrobust.src
#include ../src/quaidsendog.src
#include ../src/quaidsdiagnostics.src
#include ../src/quaidsworkflow.src
#include ../src/quaidssurvey.src
#include ../src/quaidsreplicate.src
#include ../src/quaidsscenario.src
#include ../src/quaidstrend.src
#include ../src/quaidspost.src
#include ../src/quaidsdata.src
#include quaidsfixtures.src;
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

proc (1) = maxAbs(a, b);
    if rows(a) /= rows(b) or cols(a) /= cols(b);
        retp(1e300);
    endif;
    retp(maxc(maxc(abs(a - b))));
endp;

/* number of (non-overlapping) occurrences of pat in txt */
proc (1) = countOcc(txt, pat);
    local k, at;
    k = 0;
    at = strindx(txt, pat, 1);
    do while at > 0;
        k = k + 1;
        at = strindx(txt, pat, at + strlen(pat));
    endo;
    retp(k);
endp;

proc (1) = readCapture(fname);
    local t;
    t = strreplace(getf(fname, 0), chrs(13), "");
    call deleteFile(fname);
    retp(t);
endp;

struct quaidsControl aB;
struct quaidsControl aD;
struct quaidsControl aL;
struct quaidsControl aH1;
struct quaidsControl aH0;
struct quaidsControl aR1;
struct quaidsControl aR0;
struct quaidsControl aN;
struct quaidsOut qOld;
struct quaidsOut qNew;
struct quaidsWorkflowOut wfOld;
struct quaidsWorkflowOut wfOld2;
struct quaidsWorkflowOut wfNew;
struct quaidsWorkflowOut svPos;
struct quaidsWorkflowOut svKw;
struct quaidsWorkflowOut svKw2;
struct quaidsSurveyDesign des;
struct quaidsScenario sc;
struct quaidsScenario scList;
struct quaidsIncidenceOut incOld;
struct quaidsIncidenceOut incNew;
struct quaidsIncidenceOut repOld;
struct quaidsIncidenceOut repNew;
struct quaidsIncidenceOut btOld;
struct quaidsIncidenceOut btNew;
struct quaidsScenarioWorkflowOut scDef;
struct quaidsScenarioWorkflowOut scZero;
struct quaidsScenarioWorkflowOut scPsu;

/* ---------------------------------------------------------------------
** data
** --------------------------------------------------------------------- */
{ w, intcpt, prices, totexp, instr, trueP } = _quaidsSyntheticDGP(600, 20270101, 0, 1);
T = rows(w);
n = cols(w);
wt = 0.5 + (seqa(1, 1, T) % 5)/5;

sv = "wFood" $| "wHousing" $| "wTransport" $| "wCloth" $| "wOther";
pv = "pFood" $| "pHousing" $| "pTransport" $| "pCloth" $| "pOther";
data = asDF(w[., 1], sv[1]);
i = 2;
do while i <= n;
    data = dfaddcol(data, sv[i], w[., i]);
    i = i + 1;
endo;
i = 1;
do while i <= n;
    data = dfaddcol(data, pv[i], prices[., i]);
    i = i + 1;
endo;
data = dfaddcol(data, "lnx", totexp);
data = dfaddcol(data, "lninc", instr);
data = dfaddcol(data, "age", intcpt);

hh = _qsfHouseholds();
s = hh[., 6];
des = _qsfDesign(hh);
grp = quaidsWeightedQuantileGroups(hh[., 13], s, 5);
sc = _qsfScenario(3, hh);
scList = _qsfScenario(1, hh) | _qsfScenario(3, hh);
{ ws, zs, ps, xs, ins, bTs } = quaidsScenarioFixture(1, .02, 31);
qS = quaidsFit(ws, zs, ps, xs, ins, quaidsSetModel(quaidsControlCreate(), "la-aids"), s);

/* LA-AIDS control, built without any deprecated name */
aL = quaidsSetModel(quaidsControlCreate(), "la-aids");

/* evaluation point and a 2% price rise on good 1, for the welfare workflow */
qL = quaidsFit(w, intcpt, prices, totexp, instr, aL);
mWF = meanc(qL.intcptFull~prices~totexp);
iPt = mWF[1:1+qL.nint];
p0 = mWF[1+qL.nint+1:1+qL.nint+n];
x0 = mWF[1+qL.nint+n+1];
p1 = p0;
p1[1] = p1[1] + ln(1.02);

/* ---------------------------------------------------------------------
** 1. every deprecated name, called twice inside one capture: the notice
**    appears exactly once per name, and nothing else prints a notice
** --------------------------------------------------------------------- */
output file = .stage_e_notice.txt reset;
screen off;
aD = getDefaultQuaidsControl();
aD = getDefaultQuaidsControl();
aH1 = quaidsSetHomogeneity(aL, 1);
aH0 = quaidsSetHomogeneity(aL, 0);
h1 = quaidsGetHomogeneity(aH1);
h0 = quaidsGetHomogeneity(aH0);
{ erO, epO, epcO } = quaidsElas_(qL.bestB, iPt, p0, x0, aL);
{ erO2, epO2, epcO2 } = quaidsElas_(qL.bestB, iPt, p0, x0, aL);
qOld = quaidsFull(data, sv, pv, "lnx", "lninc", "age", aL);
qOld2 = quaidsFull(data, sv, pv, "lnx", "lninc", "age", aL);
wfOld = quaidsWorkflowScenarioFit(w, intcpt, prices, totexp, instr, aL, iPt, p0, p1, x0);
wfOld2 = quaidsWorkflowScenarioFit(w, intcpt, prices, totexp, instr, aL, iPt, p0, p1, x0, 0, wt);
incOld = quaidsScenarioCompare(qS.bestB, qS.bestV, zs, ps, xs, aL, scList, des, grp);
incOld = quaidsScenarioCompare(qS.bestB, qS.bestV, zs, ps, xs, aL, scList, des, grp);
call printQuaidsScenarioCompare(incOld);
call printQuaidsScenarioCompare(incOld);
sd77 = 77;
repW = s.*(1 + 0.1*(rndus(rows(s), 3, sd77) - 0.5));
repOld = quaidsScenarioReplicateFit(ws, zs, ps, xs, ins, aL, sc, ps, grp, des, repW, 1);
repOld = quaidsScenarioReplicateFit(ws, zs, ps, xs, ins, aL, sc, ps, grp, des, repW, 1, method="custom");
btOld = quaidsScenarioBootstrapFit(ws, zs, ps, xs, ins, aL, sc, ps, grp, des, 3, seed=4321);
btOld = quaidsScenarioBootstrapFit(ws, zs, ps, xs, ins, aL, sc, ps, grp, des, 3, seed=4321);
scDef = quaidsScenarioWorkflowFit(ws, zs, ps, xs, ins, aL, sc, des, grp);
scDef = quaidsScenarioWorkflowFit(ws, zs, ps, xs, ins, aL, sc, des, grp);
screen on;
output off;
cap = readCapture(".stage_e_notice.txt");

depNames = "getDefaultQuaidsControl()" $| "quaidsSetHomogeneity()" $| "quaidsGetHomogeneity()" $| "quaidsElas_()"
    $| "quaidsFull()" $| "quaidsWorkflowScenarioFit()" $| "quaidsScenarioCompare()" $| "printQuaidsScenarioCompare()"
    $| "quaidsScenarioReplicateFit()" $| "quaidsScenarioBootstrapFit()";
repls = "quaidsControlCreate()" $| "quaidsSetRestrictions()" $| "quaidsGetRestrictions()" $| "quaidsElasFit()"
    $| "quaidsFullFit(data, shareVars, extraVars, priceVars, totexpVar, instrVars, aCtl, weight=0)"
    $| "quaidsWorkflowWelfareFit()" $| "_quaidsScenarioCompare() (internal; not public API)"
    $| "_printQuaidsScenarioCompare() (internal; not public API)"
    $| "_quaidsScenarioReplicateFit() (internal; not public API)"
    $| "_quaidsScenarioBootstrapFit() (internal; not public API)";
i = 1;
do while i <= rows(depNames);
    msg = "NOTE: " $+ depNames[i] $+ " is deprecated and will be removed in 1.0.0; use " $+ repls[i] $+ " instead (shown once per session).";
    call check(countOcc(cap, msg) == 1, "notice for " $+ depNames[i] $+ " appears exactly once in two calls, naming " $+ repls[i]);
    i = i + 1;
endo;
pn = "NOTE: quaidsScenarioWorkflowFit() without clusterId= gives HC1 SEs that ignore des.psu; from 1.0.0 the default clusters on des.psu.";
call check(countOcc(cap, pn) == 1, "scenario workflow without clusterId= on a design with PSUs: one note in two calls");
call check(countOcc(cap, "NOTE: ") == rows(depNames) + 1, "no other notice is printed (" $+ ftos(countOcc(cap, "NOTE: "), "%*.*lf", 1, 0) $+ " notes)");

/* the new names print no notice */
output file = .stage_e_quiet.txt reset;
screen off;
aB = quaidsControlCreate();
aN = quaidsSetModel(quaidsControlCreate(), "aids");
aR1 = quaidsSetRestrictions(aL, "homogeneity+symmetry");
aR0 = quaidsSetRestrictions(aL, "none");
r1 = quaidsGetRestrictions(aR1);
r0 = quaidsGetRestrictions(aR0);
qNew = quaidsFullFit(data, sv, "age", pv, "lnx", "lninc", aL);
wfNew = quaidsWorkflowWelfareFit(w, intcpt, prices, totexp, instr, aL, iPt, p0, p1, x0);
incNew = _quaidsScenarioCompare(qS.bestB, qS.bestV, zs, ps, xs, aL, scList, des, grp);
repNew = _quaidsScenarioReplicateFit(ws, zs, ps, xs, ins, aL, sc, ps, grp, des, repW, 1, method="custom");
btNew = _quaidsScenarioBootstrapFit(ws, zs, ps, xs, ins, aL, sc, ps, grp, des, 3, seed=4321);
scZero = quaidsScenarioWorkflowFit(ws, zs, ps, xs, ins, aL, sc, des, grp, clusterId=0);
scPsu = quaidsScenarioWorkflowFit(ws, zs, ps, xs, ins, aL, sc, des, grp, clusterId=des.psu);
screen on;
output off;
capQ = readCapture(".stage_e_quiet.txt");
call check(countOcc(capQ, "NOTE: ") == 0 and countOcc(capQ, "deprecated") == 0,
    "the new names, quaidsControlCreate() and explicit clusterId= print no notice");

/* ---------------------------------------------------------------------
** 2. U5/P1: quaidsControlCreate(), quaidsSetModel(), getDefaultQuaidsControl()
** --------------------------------------------------------------------- */
call check(aB.linear == 0 and aB.maxiter == 50 and aB.homogenous == 1 and aB.alpha0 == 0 and aB.err == .0001
    and aB.b0 == 0 and aB.relax == 1 and aB.exogenous == 0 and aB.othnam $== "" and aB.goodNames == 0
    and aB.shifterNames == 0 and aB.instrNames == 0,
    "quaidsControlCreate() keeps the 0.x defaults (linear 0, maxiter 50); name fields 0");
aNp = quaidsControlCreate;
call check(aNp.linear == 0 and aNp.maxiter == 50 and aNp.homogenous == 1,
    "the old spelling quaidsControlCreate; without parentheses still compiles and gives the defaults");
aK = quaidsControlCreate();
aK.err = .001;
aK.relax = .5;
aK = quaidsSetRestrictions(aK, "none");
aK = quaidsSetModel(aK, "aids");
call check(aK.linear == 1 and aK.maxiter == 50 and aK.err == .001 and aK.relax == .5 and aK.homogenous == 0,
    "quaidsSetModel sets only linear and maxiter and keeps every other field");
call check(aD.linear == aB.linear and aD.maxiter == aB.maxiter and aD.homogenous == aB.homogenous
    and aD.err == aB.err and aD.relax == aB.relax and aD.exogenous == aB.exogenous,
    "getDefaultQuaidsControl() returns quaidsControlCreate()'s struct");
a1 = quaidsSetModel(quaidsControlCreate(), "la-aids");
a2 = quaidsSetModel(quaidsControlCreate(), "LA-AIDS");
a3 = quaidsSetModel(quaidsControlCreate(), "stone-quaids");
a4 = quaidsSetModel(quaidsControlCreate(), "quaids");
call check(a1.linear == 1 and a1.maxiter == 1 and a2.linear == 1 and a2.maxiter == 1
    and aN.linear == 1 and aN.maxiter == 50 and a3.linear == 0 and a3.maxiter == 1
    and a4.linear == 0 and a4.maxiter == 50 and a1.homogenous == 1 and a1.err == .0001,
    "quaidsSetModel la-aids / LA-AIDS / aids / stone-quaids / quaids set linear and maxiter, other fields default");
q1 = quaidsFit(w, intcpt, prices, totexp, instr, a1);
aHand = quaidsControlCreate();
aHand.linear = 1;
aHand.maxiter = 1;
qHand = quaidsFit(w, intcpt, prices, totexp, instr, aHand);
call check(q1.model $== "LA-AIDS" and maxAbs(q1.bestB, qHand.bestB) == 0 and maxAbs(q1.bestV, qHand.bestV) == 0,
    "quaidsSetModel \"la-aids\" fit equals the hand-set linear = 1, maxiter = 1 fit exactly (LA-AIDS)");
q3 = quaidsFit(w, intcpt, prices, totexp, instr, a3);
call check(q3.model $== "Stone QUAIDS", "quaidsSetModel \"stone-quaids\" is labelled Stone QUAIDS");

/* ---------------------------------------------------------------------
** 3. U15: quaidsSetRestrictions / quaidsGetRestrictions
** --------------------------------------------------------------------- */
call check(aR1.homogenous == aH1.homogenous and aR0.homogenous == aH0.homogenous and aR1.homogenous == 1
    and aR0.homogenous == 0, "quaidsSetRestrictions(\"homogeneity+symmetry\"/\"none\") == quaidsSetHomogeneity(1/0)");
call check(r1 $== "homogeneity+symmetry" and r0 $== "none" and h1 == 1 and h0 == 0,
    "quaidsGetRestrictions and the deprecated quaidsGetHomogeneity read back the setting");
qR0 = quaidsFit(w, intcpt, prices, totexp, instr, aR0);
qH0 = quaidsFit(w, intcpt, prices, totexp, instr, aH0);
call check(maxAbs(qR0.bestB, qH0.bestB) == 0 and maxAbs(qR0.bestV, qH0.bestV) == 0 and qR0.homogeneous == 0,
    "unrestricted fit: identical estimates through either setter");

/* ---------------------------------------------------------------------
** 4. P1: quaidsElas_() == quaidsElasFit() point estimates
** --------------------------------------------------------------------- */
eF = quaidsElasFit(qL.bestB, qL.bestV, iPt, p0, x0, aL);
call check(maxAbs(erO, eF.er) == 0 and maxAbs(epO, eF.ep) == 0 and maxAbs(epcO, eF.epc) == 0
    and maxAbs(erO2, erO) == 0, "quaidsElas_() equals quaidsElasFit()'s point elasticities exactly");

/* ---------------------------------------------------------------------
** 5. U12/U7: quaidsFull() == quaidsFullFit() (new order) == quaidsFit()
** --------------------------------------------------------------------- */
call check(maxAbs(qOld.bestB, qL.bestB) == 0 and maxAbs(qOld.bestV, qL.bestV) == 0 and maxAbs(qOld2.bestB, qOld.bestB) == 0,
    "quaidsFull() (deprecated) still equals quaidsFit() on the selected matrices exactly");
call check(maxAbs(qNew.bestB, qOld.bestB) == 0 and maxAbs(qNew.bestV, qOld.bestV) == 0 and qNew.symStat == qOld.symStat,
    "quaidsFullFit(data, shareVars, extraVars, priceVars, totexpVar, instrVars, aCtl) equals quaidsFull() exactly");
call check(qOld.wnam[1] $== "W1" and qNew.wnam[1] $== "wFood" and qNew.xnam[2] $== "age" and qNew.znam[1] $== "lninc",
    "quaidsFull() keeps W1.. names (unchanged output); quaidsFullFit() uses the column names");
fd = quaidsFullData(data, sv, "age", pv, "lnx", "lninc");
call check(maxAbs(fd.w, w) == 0 and maxAbs(fd.intcpt, intcpt) == 0 and maxAbs(fd.prices, prices) == 0
    and maxAbs(fd.totexp, totexp) == 0 and maxAbs(fd.instr, instr) == 0 and fd.shifterNames[1] $== "age",
    "quaidsFullData(data, shareVars, extraVars, priceVars, totexpVar, instrVars) selects the matrix-API order");
qNW = quaidsFullFit(data, sv, "age", pv, "lnx", "lninc", aL, weight=wt);
qMW = quaidsFit(w, intcpt, prices, totexp, instr, aL, wt);
call check(qNW.weighted == 1 and maxAbs(qNW.bestB, qMW.bestB) == 0 and maxAbs(qNW.bestV, qMW.bestV) == 0,
    "quaidsFullFit(..., weight=wt) equals quaidsFit(..., wt) exactly");

/* ---------------------------------------------------------------------
** 6. U1: quaidsWorkflowScenarioFit() == quaidsWorkflowWelfareFit()
** --------------------------------------------------------------------- */
call check(wfNew.welfareValid == 1 and wfOld.cv == wfNew.cv and wfOld.ev == wfNew.ev and wfOld.seCV == wfNew.seCV
    and wfOld.seEV == wfNew.seEV and maxAbs(wfOld.bestB, wfNew.bestB) == 0 and maxAbs(wfOld.bestV, wfNew.bestV) == 0
    and wfOld.seCVRobust == wfNew.seCVRobust and maxAbs(wfOld.shares, wfNew.shares) == 0,
    "quaidsWorkflowScenarioFit() equals quaidsWorkflowWelfareFit() exactly (CV, EV, SEs, robust SEs, estimates)");
wfNewW = quaidsWorkflowWelfareFit(w, intcpt, prices, totexp, instr, aL, iPt, p0, p1, x0, weight=wt);
call check(wfOld2.weighted == 1 and wfOld2.cv == wfNewW.cv and wfOld2.seCV == wfNewW.seCV and maxAbs(wfOld2.bestB, wfNewW.bestB) == 0,
    "weighted: the old positional (clusterId, weight) call equals the new keyword call");

/* ---------------------------------------------------------------------
** 7. U7: quaidsSurveyWorkflowFit() weight positional == weight= keyword
** --------------------------------------------------------------------- */
svPos = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, aL, wt);
svKw = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, aL, weight=wt);
clus = ceil(seqa(1, 1, T)/10);
svKw2 = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, aL, clusterId=clus, weight=wt);
svPos2 = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, aL, wt, clus);
call check(svPos.surveyWeighted == 1 and maxAbs(svPos.bestB, svKw.bestB) == 0 and maxAbs(svPos.shares, svKw.shares) == 0
    and maxAbs(svPos.incomeElas, svKw.incomeElas) == 0 and maxAbs(svPos.robustBestV, svKw.robustBestV) == 0,
    "quaidsSurveyWorkflowFit: positional weight == weight= keyword, exactly");
call check(maxAbs(svPos2.robustBestV, svKw2.robustBestV) == 0 and maxAbs(svKw2.robustBestV, svKw.robustBestV) > 0,
    "quaidsSurveyWorkflowFit: (weight, clusterId) positional == clusterId=, weight= in the other order; clustering changes the robust V");

/* ---------------------------------------------------------------------
** 8. P2: the deprecated scenario aliases == the underscore procedures
** --------------------------------------------------------------------- */
okC = rows(incOld) == rows(incNew) and rows(incNew) == 2;
i = 1;
do while okC and i <= rows(incNew);
    okC = okC and maxAbs(incOld[i].cv, incNew[i].cv) == 0 and maxAbs(incOld[i].cvSeParam, incNew[i].cvSeParam) == 0
        and maxAbs(incOld[i].evSeDesign, incNew[i].evSeDesign) == 0;
    i = i + 1;
endo;
call check(okC, "quaidsScenarioCompare() equals _quaidsScenarioCompare() exactly (each scenario)");
output file = .stage_e_pc_old.txt reset;
screen off;
call printQuaidsScenarioCompare(incOld);
screen on;
output off;
output file = .stage_e_pc_new.txt reset;
screen off;
call _printQuaidsScenarioCompare(incNew);
screen on;
output off;
pcOld = readCapture(".stage_e_pc_old.txt");
pcNew = readCapture(".stage_e_pc_new.txt");
call check(strlen(pcNew) > 100 and pcOld $== pcNew, "printQuaidsScenarioCompare() prints exactly what _printQuaidsScenarioCompare() prints (after its one notice)");
call check(maxAbs(repOld.cv, repNew.cv) == 0 and maxAbs(repOld.cvSeRep, repNew.cvSeRep) == 0 and maxAbs(repOld.repUsed, repNew.repUsed) == 0,
    "quaidsScenarioReplicateFit() equals _quaidsScenarioReplicateFit() exactly");
call check(maxAbs(btOld.cv, btNew.cv) == 0 and maxAbs(btOld.cvSeRep, btNew.cvSeRep) == 0,
    "quaidsScenarioBootstrapFit() equals _quaidsScenarioBootstrapFit() exactly (same seed)");

/* ---------------------------------------------------------------------
** 9. U7: scenario workflow cluster default
** --------------------------------------------------------------------- */
call check(maxAbs(scDef.incRobust.cvSeParam, scZero.incRobust.cvSeParam) == 0 and maxAbs(scDef.bestB, scZero.bestB) == 0
    and maxAbs(scDef.inc.cv, scZero.inc.cv) == 0,
    "quaidsScenarioWorkflowFit without clusterId= equals clusterId=0 exactly (HC1, as before)");
call check(scPsu.robustValid == 1 and maxAbs(scPsu.incRobust.cvSeParam, scZero.incRobust.cvSeParam) > 0,
    "clusterId=des.psu clusters on the PSUs (robust seParam differs from HC1)");

/* ---------------------------------------------------------------------
** 10. U3: control names
** --------------------------------------------------------------------- */
aNm = quaidsSetControlNames(aL, "Food" $| "Housing" $| "Transport" $| "Cloth" $| "Other", "Age", "Income");
qNm = quaidsFit(w, intcpt, prices, totexp, instr, aNm);
call check(maxAbs(qNm.bestB, qL.bestB) == 0 and maxAbs(qNm.bestV, qL.bestV) == 0 and qNm.symStat == qL.symStat,
    "control names do not change the fit");
call check(qNm.wnam[1] $== "Food" and qNm.wnam[3] $== "Transpor" and qNm.xnam[1] $== "CONSTANT" and qNm.xnam[2] $== "Age"
    and qNm.znam[1] $== "Income", "quaidsFit() names goods, shifters and instruments from aCtl (cut to 8 characters)");
qSN = quaidsSetNames(qL, "Food" $| "Housing" $| "Transport" $| "Cloth" $| "Other", "Age", "Income");
call check(qSN.wnam $== qNm.wnam and qSN.xnam $== qNm.xnam and qSN.znam $== qNm.znam,
    "the control names equal quaidsSetNames() after the fit");
eN = quaidsElasFit(qL.bestB, qL.bestV, iPt, p0, x0, aNm);
sN = quaidsSharesFit(qL.bestB, qL.bestV, iPt, p0, x0, aNm);
call check(eN.wnam[2] $== "Housing" and sN.wnam[5] $== "Other" and maxAbs(eN.er, eF.er) == 0,
    "quaidsElasFit()/quaidsSharesFit() use the control names; values unchanged");
aNm0 = quaidsSetControlNames(aNm, 0);
qNm0 = quaidsFit(w, intcpt, prices, totexp, instr, aNm0);
call check(qNm0.wnam[1] $== "W1" and qNm0.xnam[2] $== "X1" and qNm0.znam[1] $== "Z1",
    "quaidsSetControlNames(aCtl, 0) clears the names (W1.., X1.., Z1..)");
struct quaidsControl hCtl;
hCtl.maxiter = 1; hCtl.alpha0 = 0; hCtl.othnam = ""; hCtl.linear = 1;
hCtl.homogenous = 1; hCtl.err = .0001; hCtl.b0 = 0; hCtl.relax = 1;
qHc = quaidsFit(w, intcpt, prices, totexp, instr, hCtl);
call check(maxAbs(qHc.bestB, qL.bestB) == 0 and qHc.wnam[1] $== "W1",
    "a hand-built control with othnam = \"\" and the name fields unset fits as before");

/* deprecated othnam: one string, names separated by spaces, commas or
   tabs, in the old layout (shifters, goods, instruments); mapped to the
   name fields with a one-time notice */
struct quaidsControl aOn;
aOn = aL;
aOn.othnam = "Age Food,Housing Transport  Cloth Other Income";
output file = .stage_e_othnam.txt reset;
screen off;
qOn = quaidsFit(w, intcpt, prices, totexp, instr, aOn);
qOn2 = quaidsFit(w, intcpt, prices, totexp, instr, aOn);
eOn = quaidsElasFit(qL.bestB, qL.bestV, iPt, p0, x0, aOn);
sOn = quaidsSharesFit(qL.bestB, qL.bestV, iPt, p0, x0, aOn);
screen on;
output off;
capO = readCapture(".stage_e_othnam.txt");
call check(countOcc(capO, "NOTE: aCtl.othnam is deprecated and will be removed in 1.0.0; use aCtl = quaidsSetControlNames(aCtl, goodNames, shifterNames, instrNames) instead (shown once per session).") == 1
    and countOcc(capO, "NOTE: ") == 1, "a non-empty othnam prints its notice exactly once (two fits, elasticities, shares)");
call check(maxAbs(qOn.bestB, qNm.bestB) == 0 and maxAbs(qOn.bestV, qNm.bestV) == 0 and qOn.wnam $== qNm.wnam
    and qOn.xnam $== qNm.xnam and qOn.znam $== qNm.znam and qOn2.wnam $== qNm.wnam,
    "othnam \"Age Food,Housing ...\" gives exactly the fit and names of quaidsSetControlNames()");
call check(eOn.wnam $== eN.wnam and sOn.wnam $== sN.wnam and maxAbs(eOn.er, eN.er) == 0,
    "quaidsElasFit()/quaidsSharesFit() read the goods from othnam after the shifters, as quaidsFit()");
aOn2 = quaidsSetControlNames(aOn, "A" $| "B" $| "C" $| "D" $| "E");
qOn3 = quaidsFit(w, intcpt, prices, totexp, instr, aOn2);
call check(qOn3.wnam[1] $== "A" and qOn3.xnam[2] $== "Age",
    "a set goodNames takes precedence over othnam; unset blocks still come from othnam");

/* ---------------------------------------------------------------------
** 11. U16: quaidsEndogOut aligned names
** --------------------------------------------------------------------- */
eo = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aL);
call check(eo.endogTestValid == eo.testValid and eo.endogTestStat == eo.stat and eo.endogTestPval == eo.pval
    and eo.endogTestDf == eo.df and eo.endogTestReason $== eo.testReason and eo.endogRobustValid == eo.robustValid
    and eo.endogRobustType $== eo.robustType and scalmiss(eo.endogRobustStat) and scalmiss(eo.endogRobustPval)
    and eo.endogRobustReason $== eo.robustReason and eo.testValid == 1,
    "quaidsEndogOut endogTest*/endogRobust* hold the values of the deprecated short names");
wfE = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aL);
call check(wfE.endogRobustReason $== eo.endogRobustReason and abs(wfE.endogTestStat - eo.endogTestStat) < 1e-10*abs(eo.endogTestStat),
    "the aligned names match quaidsWorkflowOut's endogTestStat/endogRobustReason");

/* ---------------------------------------------------------------------
** 12. migration with share columns that collide in 8 characters
**     (food_exp1..food_exp5): quaidsFull() accepts them (names W1..);
**     quaidsFullFit() stops (guard_error_cases/fullfit_name_collision.e);
**     the documented workaround, quaidsFullData() + quaidsFit(), gives the
**     same fit, and quaidsSetNames() can then give distinct names
** --------------------------------------------------------------------- */
svC = "food_exp1" $| "food_exp2" $| "food_exp3" $| "food_exp4" $| "food_exp5";
dataC = asDF(w[., 1], svC[1]);
i = 2;
do while i <= n;
    dataC = dfaddcol(dataC, svC[i], w[., i]);
    i = i + 1;
endo;
i = 1;
do while i <= n;
    dataC = dfaddcol(dataC, pv[i], prices[., i]);
    i = i + 1;
endo;
dataC = dfaddcol(dataC, "lnx", totexp);
dataC = dfaddcol(dataC, "lninc", instr);
dataC = dfaddcol(dataC, "age", intcpt);
qOldC = quaidsFull(dataC, svC, pv, "lnx", "lninc", "age", aL);
fdC = quaidsFullData(dataC, svC, "age", pv, "lnx", "lninc");
qWkC = quaidsFit(fdC.w, fdC.intcpt, fdC.prices, fdC.totexp, fdC.instr, aL);
call check(maxAbs(qOldC.bestB, qL.bestB) == 0 and maxAbs(qOldC.bestV, qL.bestV) == 0 and qOldC.wnam[1] $== "W1",
    "quaidsFull() accepts share columns that collide in 8 characters (goods named W1..)");
call check(maxAbs(qWkC.bestB, qOldC.bestB) == 0 and maxAbs(qWkC.bestV, qOldC.bestV) == 0 and qWkC.symStat == qOldC.symStat,
    "workaround quaidsFullData() + quaidsFit() on colliding columns equals quaidsFull() exactly");
qWkC = quaidsSetNames(qWkC, "food1" $| "food2" $| "food3" $| "food4" $| "food5", 0, 0);
call check(qWkC.wnam[2] $== "food2" and maxAbs(qWkC.bestB, qOldC.bestB) == 0,
    "quaidsSetNames() then gives distinct good names without changing the fit");

print;
if nfail == 0;
    print "ALL " $+ ftocv(ncheck, 1, 0) $+ " CHECKS PASSED";
else;
    print "" $+ ftocv(nfail, 1, 0) $+ " CHECKS FAILED";
endif;
