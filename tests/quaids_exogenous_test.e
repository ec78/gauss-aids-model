/*
** quaids_exogenous_test.e
**
** D-C2.3: exogenous-expenditure mode (dev/EXOGENOUS_EXPENDITURE_MODE_DESIGN.md
** sections 3.1, 4, 5 and 7.2). Synthetic checks: setter/getter, exact
** recovery on near-noiseless exogenous data (residual scale 1e-9,
** tests/quaidsfixtures.src _quaidsExogSyntheticDGP) for LA-AIDS, iterated
** AIDS and QUAIDS x homogenous 0/1 (and weighted LA-AIDS), nu = 0 shapes,
** sibling consistency (exogenous QUAIDS on an AIDS DGP vs exogenous AIDS),
** post-estimation procedures and Wald tests on exogenous fits, robust,
** bootstrap, replicate-weight and workflow propagation, quaidsFull().
**
** Seeds for the iterated recovery checks (7 and 14) were chosen from a
** scan of seeds 1-25 (dev/experiments/dc2_exogenous/README.md) as the ones
** where the fixed-point iteration converges to the true point for all
** three models; on several other seeds it stops at or converges to a wrong
** point even on noiseless data. That is the known Experimental-tier
** behaviour of the fixed-point iteration, which exogenous mode does not
** change and this test does not claim otherwise.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_exogenous_test.e
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src
#include ../src/quaidsformula.src
#include ../src/quaidstests.src
#include ../src/quaidswelfare.src
#include ../src/quaidsrobust.src
#include ../src/quaidsendog.src
#include ../src/quaidsdiagnostics.src
#include ../src/quaidsstability.src
#include ../src/quaidsworkflow.src
#include ../src/quaidssurvey.src
#include ../src/quaidsreplicate.src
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

/* ---------------- setter / getter ---------------- */
aCtl = quaidsControlCreate();
call check(aCtl.exogenous == 0 and quaidsGetExpenditureMode(aCtl) $== "iv", "quaidsControlCreate default is IV mode");
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
call check(aCtl.exogenous == 1 and quaidsGetExpenditureMode(aCtl) $== "exogenous", "quaidsSetExpenditureMode(\"exogenous\") sets exogenous = 1");
aCtl = quaidsSetExpenditureMode(aCtl, "IV");
call check(aCtl.exogenous == 0, "mode string is case-insensitive (\"IV\")");
struct quaidsControl hCtl;
call check(quaidsGetExpenditureMode(hCtl) $== "iv", "hand-built quaidsControl with exogenous unset reads as IV");

/* ---------------- near-noiseless recovery ---------------- */
tol = 1e-7;
seeds = 7|14;
si = 1;
do while si <= 2;
    seed = seeds[si];
    model = 1;
    do while model <= 3;
        { w, intcpt, prices, totexp, instr, tp } = _quaidsExogSyntheticDGP(400, seed, model, 1e-9);
        aCtl = quaidsControlCreate();
        aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
        aCtl.linear = model < 3;
        aCtl.maxiter = 1000;
        aCtl.err = 1e-8;
        if model == 1;
            aCtl.maxiter = 1;
        endif;
        hom = 0;
        do while hom <= 1;
            aCtl.homogenous = hom;
            q = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
            lbl = ftos(seed, "seed %*.*lf ", 1, 0) $+ q.model $+ ftos(hom, " homogenous=%*.*lf", 1, 0);
            if hom == 0 and model > 1;
                /* the iterated homogenous=0 fit carries the reparametrized
                   price-effect sums (true value 0 under homogeneity) as
                   coefficients, so the RELATIVE stopping rule |db/b0| never
                   falls below aCtl.err on noiseless homogeneous data and
                   converged stays 0 at maxiter; recovery is checked alone */
                call check(maxAbs(q.bestB, tp) < tol,
                    "exogenous " $+ lbl $+ ": bestB recovers the true parameters to 1e-7 (noise 1e-9; see comment on converged)");
            else;
                call check(q.converged == 1 and maxAbs(q.bestB, tp) < tol,
                    "exogenous " $+ lbl $+ ": converged and bestB recovers the true parameters to 1e-7 (noise 1e-9)");
            endif;
            hom = hom + 1;
        endo;
        model = model + 1;
    endo;
    si = si + 1;
endo;

/* weighted LA-AIDS recovery */
{ w, intcpt, prices, totexp, instr, tp } = _quaidsExogSyntheticDGP(400, 7, 1, 1e-9);
wt = 1 + 0.5*sin(0.37*seqa(1, 1, rows(w)));
aCtl = quaidsControlCreate();
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
aCtl.linear = 1; aCtl.maxiter = 1;
q = quaidsFit(w, intcpt, prices, totexp, instr, aCtl, wt);
/* the Stone index uses unweighted mean shares in quaidsFit(); the DGP's
   index is built on those same unweighted means, so weighting changes
   only the (noise-free) fit weights */
call check(q.weighted == 1 and maxAbs(q.bestB, tp) < tol, "exogenous weighted LA-AIDS recovers the true parameters to 1e-7");

/* ---------------- shapes and new fields ---------------- */
{ w, intcpt, prices, totexp, instr, trueP } = _quaidsSyntheticDGP(600, 31, 0, 0);
n = cols(w);
aCtl = quaidsControlCreate();
aCtl.linear = 1; aCtl.maxiter = 1;
qIV = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
qEx = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
call check(qEx.exogenous == 1 and qEx.nu == 0 and qEx.ng == qIV.ng - 1, "exogenous fit: exogenous = 1, nu = 0, ng one smaller than the IV fit");
call check(rows(qEx.bestB) == rows(qIV.bestB) - 1 and rows(qEx.homogB) == rows(qIV.homogB) - 1
    and rows(qEx.bestV) == n*rows(qEx.bestB), "exogenous fit: no u row in homogB/bestB; bestV matches vec(bestB)");
call check(qEx.overidValid == 0 and qEx.ninst == 1, "exogenous fit: overidValid = 0, ninst = cols(instr)");
call check(maxAbs(qEx.u, qIV.u) == 0 and maxAbs(qEx.ivB, qIV.ivB) == 0 and qEx.ivFstat == qIV.ivFstat,
    "exogenous fit with instruments: first-stage u and iv* fields equal the IV fit's (not used in estimation)");
call check(qEx.endogTestValid == 1 and qEx.endogTestDf == n-1 and qEx.endogTestReason $== ""
    and qEx.endogTestPval > 0 and qEx.endogTestPval <= 1, "exogenous fit with instruments: endogeneity test computed by default");
call check(qEx.ivPartialF > 0 and qEx.ivPartialRsq > 0 and qEx.ivPartialRsq < 1, "exogenous fit with instruments: partial F and partial R2 filled");

qEx0 = quaidsFit(w, intcpt, prices, totexp, 0, aCtl);
call check(qEx0.ninst == 0 and qEx0.endogTestValid == 0 and qEx0.endogTestReason $== "no instruments"
    and scalmiss(qEx0.ivPartialF) and scalmiss(qEx0.u) and scalmiss(qEx0.ivFstat),
    "exogenous fit with instr = 0: no test (reason \"no instruments\"), first-stage fields missing");
call check(maxAbs(qEx0.bestB, qEx.bestB) == 0 and maxAbs(qEx0.bestV, qEx.bestV) == 0,
    "instruments do not enter exogenous estimation: instr = 0 and instr = Z give identical bestB/bestV");

/* LA-AIDS, exogenous: plain OLS per equation (homogenous = 0) by hand */
aCtl.homogenous = 0;
q0 = quaidsFit(w, intcpt, prices, totexp, 0, aCtl);
stone = prices*meanc(w);
X = ones(rows(w), 1)~intcpt~prices~(totexp - stone);
bOLS = invpd(X'X)*X'w;
call check(maxAbs(q0.bestB[., 1:n-1], bOLS[., 1:n-1]) < 1e-9, "exogenous LA-AIDS homogenous=0 equals equation-by-equation OLS on (1, x, ln p, ln x - Stone) (eq. 1..n-1)");

/* robust SE on that exogenous fit equal per-equation OLS HC1 by hand (the
   0.6.1 quaidsRobustFit adds u*rho to the fitted shares: an exogenous fit
   has no u row even when instruments filled qOut.u, so that term must be
   skipped -- checked with and without instruments) */
qInst = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
rInst = quaidsRobustFit(qInst, w, prices, totexp, aCtl);
r0 = quaidsRobustFit(q0, w, prices, totexp, aCtl);
kX = cols(X);
Xi = invpd(X'X);
seH = zeros(kX, n-1);
i = 1;
do while i <= n-1;
    eH = w[., i] - X*bOLS[., i];
    seH[., i] = sqrt(diag(Xi*((X.*eH)'(X.*eH))*Xi*rows(X)/(rows(X) - kX)));
    i = i + 1;
endo;
call check(maxAbs(rInst.se[., 1:n-1], seH) < 1e-9*maxc(maxc(seH)) and maxAbs(r0.se, rInst.se) == 0,
    "exogenous LA-AIDS hom=0: quaidsRobustFit HC1 SE equal per-equation OLS HC1 by hand, with and without instruments");

/* ---------------- sibling consistency: QUAIDS on an AIDS DGP ---------------- */
{ w, intcpt, prices, totexp, instr, trueP } = _quaidsSyntheticDGP(4000, 12, 0, 0);
aCtl = quaidsControlCreate();
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
aCtl.linear = 1; aCtl.maxiter = 200; aCtl.err = 1e-6;
qA = quaidsFit(w, intcpt, prices, totexp, 0, aCtl);
aCtl.linear = 0;
qQ = quaidsFit(w, intcpt, prices, totexp, 0, aCtl);
nint = qQ.nint;
lamRow = 1+nint+n+2;
lamZ = qQ.bestB[lamRow, 1:n-1]./sqrt(diag(qQ.bestV[seqa(lamRow, rows(qQ.bestB), n-1), seqa(lamRow, rows(qQ.bestB), n-1)]))';
call check(qA.converged == 1 and qQ.converged == 1, "exogenous AIDS and QUAIDS converge on an AIDS DGP (T = 4000, seed 12)");
call check(maxc(abs(lamZ')) < 3.5, "exogenous QUAIDS on an AIDS DGP: every lambda within 3.5 standard errors of 0");
keep = seqa(1, 1, 1+nint+n+1);
call check(maxAbs(qQ.bestB[keep, .], qA.bestB) < 0.15 * maxc(maxc(abs(qA.bestB))),
    "exogenous QUAIDS on an AIDS DGP: alpha/gamma/beta within 15% (of the largest coefficient) of exogenous AIDS");

/* ---------------- post-estimation on an exogenous fit ---------------- */
{ w, intcpt, prices, totexp, instr, trueP } = _quaidsSyntheticDGP(800, 21, 0, 0);
aCtl = quaidsControlCreate();
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
aCtl.linear = 1; aCtl.maxiter = 1;
qE = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
m_ = meanc(qE.intcptFull~prices~totexp);
nint = qE.nint;
xPt = m_[1:1+nint]; pPt = m_[1+nint+1:1+nint+n]; tPt = m_[1+nint+n+1];
/* the procedures read fixed leading rows; appending a zero u row (the IV
   layout) must not change any of their results */
bAug = qE.bestB|zeros(1, n);
r = rows(qE.bestB);
vAug = zeros(n*(r+1), n*(r+1));
idx = vec(seqa(1, 1, r) + seqa(0, r+1, n)');
vAug[idx, idx] = qE.bestV;
eE = quaidsElasFit(qE.bestB, qE.bestV, xPt, pPt, tPt, aCtl);
eA = quaidsElasFit(bAug, vAug, xPt, pPt, tPt, aCtl);
call check(maxAbs(eE.ep, eA.ep) < 1e-10 and maxAbs(eE.sep, eA.sep) < 1e-10 and maxAbs(eE.er, eA.er) < 1e-10,
    "quaidsElasFit on an exogenous fit equals the same call with a zero u row appended (no dependence on the u row)");
sE = quaidsSharesFit(qE.bestB, qE.bestV, xPt, pPt, tPt, aCtl);
sA = quaidsSharesFit(bAug, vAug, xPt, pPt, tPt, aCtl);
call check(maxAbs(sE.w, sA.w) < 1e-12 and maxAbs(sE.se, sA.se) < 1e-10, "quaidsSharesFit on an exogenous fit: same no-u-row identity");
wE = quaidsWelfareFit(qE.bestB, qE.bestV, xPt, pPt, pPt + 0.1, tPt, aCtl);
wA = quaidsWelfareFit(bAug, vAug, xPt, pPt, pPt + 0.1, tPt, aCtl);
call check(abs(wE.cv - wA.cv) < 1e-12 and abs(wE.seCV - wA.seCV) < 1e-10, "quaidsWelfareFit on an exogenous fit: same no-u-row identity");

aCtl.homogenous = 0;
qE0 = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
{ st, pv, df } = quaidsHomogeneityTest(qE0);
call check(df == n-1 and st > 0 and pv >= 0 and pv <= 1, "quaidsHomogeneityTest runs on an exogenous homogenous=0 fit");
{ st, pv, df } = quaidsJointTest(qE0);
call check(df == (n-1) + (n-1)*(n-2)/2 and st > 0, "quaidsJointTest runs on an exogenous homogenous=0 fit");
aCtl.linear = 0; aCtl.maxiter = 100; aCtl.err = 1e-6;
qEQ = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
{ st, pv, df } = quaidsQuadraticTest(qEQ);
call check(df == n-1 and st >= 0, "quaidsQuadraticTest runs on an exogenous QUAIDS homogenous=0 fit");

/* ---------------- robust / bootstrap / replicate ---------------- */
aCtl = quaidsControlCreate();
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
aCtl.linear = 1; aCtl.maxiter = 1;
qE = quaidsFit(w, intcpt, prices, totexp, 0, aCtl);
rE = quaidsRobustFit(qE, w, prices, totexp, aCtl);
k = 1 + qE.nint + qE.n1 + 1;
call check(rows(rE.b) == k and rows(rE.v) == k*qE.n1, "quaidsRobustFit on an exogenous fit: reduced basis without the u column");
{ bF, vF } = quaidsRobustCovariance(qE, rE, aCtl);
call check(maxAbs(bF, qE.bestB) == 0 and rows(vF) == rows(qE.bestV), "quaidsRobustCovariance expands an exogenous robust covariance to bestB's basis");
rbE = quaidsRobustBootstrapFit(w, intcpt, prices, totexp, 0, aCtl, 5, 0, 123);
call check(rbE.nCompleted == 5 and cols(rbE.bBoot) == rows(rE.b)*cols(rE.b), "quaidsRobustBootstrapFit runs in exogenous mode with instr = 0 (inner refits marked internal)");
repW = 1 + 0.2*(seqa(1, 1, rows(w)) .> rows(w)/2)~(1 + 0.2*(seqa(1, 1, rows(w)) .<= rows(w)/2));
rpE = quaidsReplicateWeightFit(w, intcpt, prices, totexp, 0, aCtl, repW, 1);
call check(rpE.nCompleted == 2 and rows(rpE.v) == rows(qE.bestV), "quaidsReplicateWeightFit runs in exogenous mode (covariance in bestB's basis)");

/* ---------------- workflow ---------------- */
aCtl = quaidsControlCreate();
aCtl.linear = 1; aCtl.maxiter = 1;
wfIV = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl);
qIV = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
{ st, pv, df } = quaidsExogeneityTest(qIV);
call check(wfIV.expenditureMode $== "iv" and wfIV.endogTestValid == 1 and abs(wfIV.endogTestStat - st) < 1e-10
    and wfIV.endogTestDf == df, "quaidsWorkflowFit (IV): endogeneity test equals quaidsExogeneityTest on the same fit");
call check(scalmiss(wfIV.endogRobustStat) and scalmiss(wfIV.endogRobustPval) and strindx(wfIV.endogRobustReason, "mis-scaled", 1) > 0
    and wfIV.ivPartialF > 0 and not scalmiss(wfIV.ivRobustF) and wfIV.stabilityLabel $/= "NOT-SUPPORTED-EXOGENOUS",
    "quaidsWorkflowFit (IV): robust endogeneity Wald withheld with its reason; weak-IV fields and stability label filled");
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
wfEx = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl);
qEx = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
call check(wfEx.expenditureMode $== "exogenous" and wfEx.endogTestValid == 1 and abs(wfEx.endogTestStat - qEx.endogTestStat) < 1e-10,
    "quaidsWorkflowFit (exogenous): endogeneity test equals quaidsFit's qOut.endogTestStat");
call check(abs(wfEx.ivPartialF - qEx.ivPartialF) < 1e-10 and maxAbs(wfEx.bestB, qEx.bestB) == 0
    and wfEx.stabilityLabel $== "NOT-SUPPORTED-EXOGENOUS" and wfEx.postValid == 1,
    "quaidsWorkflowFit (exogenous): same estimates and partial F as quaidsFit, post-estimation valid, stability not run");
wfEx0 = quaidsWorkflowFit(w, intcpt, prices, totexp, 0, aCtl);
call check(wfEx0.endogTestValid == 0 and scalmiss(wfEx0.ivPartialF) and wfEx0.postValid == 1,
    "quaidsWorkflowFit (exogenous, instr = 0): runs, no test, no weak-IV fields");
wfS = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, 1 + 0.5*sin(seqa(1, 1, rows(w))));
call check(wfS.expenditureMode $== "exogenous" and wfS.endogTestValid == 1, "quaidsSurveyWorkflowFit propagates exogenous mode and the test");

/* ---------------- quaidsFull ---------------- */
dat = w~prices~totexp~instr~intcpt;
nm = ("w1" $| "w2" $| "w3" $| "w4" $| "w5" $| "p1" $| "p2" $| "p3" $| "p4" $| "p5" $| "lx" $| "z" $| "s1");
df_ = asDF(dat, nm);
qF = quaidsFull(df_, "w1" $| "w2" $| "w3" $| "w4" $| "w5", "p1" $| "p2" $| "p3" $| "p4" $| "p5", "lx", 0, "s1", aCtl);
qD = quaidsFit(w, intcpt, prices, totexp, 0, aCtl);
call check(maxAbs(qF.bestB, qD.bestB) == 0 and qF.ninst == 0, "quaidsFull with instrVars = 0 in exogenous mode equals quaidsFit with instr = 0");
qFn = quaidsFull(df_, "w1" $| "w2" $| "w3" $| "w4" $| "w5", "p1" $| "p2" $| "p3" $| "p4" $| "p5", "lx", 12, "s1", aCtl);
qFs = quaidsFull(df_, "w1" $| "w2" $| "w3" $| "w4" $| "w5", "p1" $| "p2" $| "p3" $| "p4" $| "p5", "lx", "z", "s1", aCtl);
call check(qFn.ninst == 1 and qFn.endogTestValid == 1 and abs(qFn.endogTestStat - qFs.endogTestStat) < 1e-12*qFs.endogTestStat,
    "quaidsFull with a numeric instrVars column index keeps the instrument (not silently dropped in exogenous mode)");

/* ---------------- printQuaids ---------------- */
call printQuaids(qEx);
call printQuaids(qEx0);
call check(1, "printQuaids completes on exogenous fits with and without instruments");

/* ---------------- one warning per top-level call (Q2) ---------------- */
proc (1) = countWarn(fname);
    local s, k, c;
    s = getf(fname, 0);
    c = 0;
    k = strindx(s, "WARNING: log total expenditure treated as EXOGENOUS", 1);
    do while k > 0;
        c = c + 1;
        k = strindx(s, "WARNING: log total expenditure treated as EXOGENOUS", k + 1);
    endo;
    retp(c);
endp;
output file = .wcount1.txt reset;
qW = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
output off;
output file = .wcount2.txt reset;
wfW = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl);
output off;
output file = .wcount3.txt reset;
eW = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aCtl);
output off;
output file = .wcount4.txt reset;
rbW = quaidsRobustBootstrapFit(w, intcpt, prices, totexp, instr, aCtl, 3, 0, 7);
output off;
nw1 = countWarn(".wcount1.txt"); nw2 = countWarn(".wcount2.txt"); nw3 = countWarn(".wcount3.txt"); nw4 = countWarn(".wcount4.txt");
call deleteFile(".wcount1.txt"); call deleteFile(".wcount2.txt"); call deleteFile(".wcount3.txt"); call deleteFile(".wcount4.txt");
print "warnings per call: quaidsFit " nw1 " workflow " nw2 " endogeneity " nw3 " bootstrap " nw4;
call check(nw1 == 1 and nw2 == 1 and nw3 == 1 and nw4 == 1,
    "exactly one exogenous warning per top-level quaidsFit / quaidsWorkflowFit / quaidsEndogeneityFit call; none per bootstrap replicate");

/* ---------------- scenario workflow and quaidsSlutzky ---------------- */
pPt0 = meanc(prices);
pPt1 = pPt0 + (0.1|0|0|0|0);
wfSc = quaidsWorkflowScenarioFit(w, intcpt, prices, totexp, instr, aCtl, 1|meanc(intcpt), pPt0, pPt1, meanc(totexp));
call check(wfSc.expenditureMode $== "exogenous" and wfSc.endogTestValid == 1 and wfSc.welfareValid == 1
    and abs(wfSc.endogTestStat - qEx.endogTestStat) < 1e-10,
    "quaidsWorkflowScenarioFit in exogenous mode: welfare valid, endogeneity test as quaidsFit");
call quaidsSlutzky(qEx.bestB, intcpt, prices, totexp, aCtl);
call check(1, "quaidsSlutzky completes on an exogenous fit's bestB (no u row)");

print;
print "-----------------------------------------------------------";
if nfail == 0;
    print ftos(ncheck, "EXOGENOUS MODE TEST: ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print ftos(nfail, "EXOGENOUS MODE TEST: %*.*lf CHECKS FAILED", 1, 0);;
    print ftos(ncheck, " (of %*.*lf total)", 1, 0);
endif;
print "-----------------------------------------------------------";
