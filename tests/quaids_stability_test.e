/*
** quaids_stability_test.e
**
** PR-202 stage D3: contract tests for src/quaidsstability.src
** (quaidsStabilityDiagnostics / quaidsStabilityMultiStart), per
** dev/PR202_STABILITY_DIAGNOSTIC_DESIGN.md section 8 under the frozen
** protocol dev/PR202_STABILITY_D2_PROTOCOL.md.
**
**   A. Pure classifier and helper checks: every precedence branch, strict
**      tolerance edges, ties to the lowest source, single-linkage
**      clustering, and invalid/NaN candidates never reaching a summary.
**   B. Cheap tier on real fits and on mutated copies of them.
**   C. Multi-start tier on real fits: NOT-ITERATED, NOT-CONVERGED, a
**      unique stable fit, DOMINATED, MULTIPLE-SOLUTIONS, invalid arms,
**      PROBE-FAILED for homogenous = 0 and for weights, user b0,
**      determinism and RNG isolation.
**
** Synthetic data: DEVELOPMENT seeds 1-30 of _quaidsSyntheticDGP(3000,
** seed, q, 1) only (the D1 calibration seeds). No held-out seed (31-200,
** 6001-6400) is used here or anywhere in D3. Reference numbers in C come
** from the frozen D1 outputs (dev/experiments/pr202_stability_d1/out/).
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_stability_test.e
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidsstability.src;
#include quaidsfixtures.src;

ncheck = 0;
nfail = 0;
proc (0) = check(cond, label);
    ncheck = ncheck + 1;
    if cond;
        print "PASS  " $+ label;
    else;
        nfail = nfail + 1;
        print "FAIL  " $+ label;
    endif;
endp;

/* exact, missing-aware equality */
proc (1) = same(a, b);
    retp(_quaidsStabSame(a, b));
endp;

proc (1) = sameMulti(struct quaidsStabilityMultiStartOut a, struct quaidsStabilityMultiStartOut b);
    retp(same(a.status, b.status) and (a.statusLabel $== b.statusLabel)
        and same(a.applicable, b.applicable) and same(a.outsideEvidence, b.outsideEvidence)
        and same(a.startStable, b.startStable) and same(a.nArms, b.nArms)
        and same(a.nConverged, b.nConverged) and same(a.nValid, b.nValid)
        and same(a.nClusters, b.nClusters) and same(a.dominated, b.dominated)
        and same(a.armConverged, b.armConverged) and same(a.armValid, b.armValid)
        and same(a.armIterations, b.armIterations) and same(a.armCrit, b.armCrit)
        and same(a.armCluster, b.armCluster) and same(a.armCoefDist, b.armCoefDist)
        and same(a.armShareDist, b.armShareDist) and same(a.critUser, b.critUser)
        and same(a.critBest, b.critBest) and same(a.critGap, b.critGap)
        and same(a.bestSource, b.bestSource) and same(a.probeRun, b.probeRun)
        and same(a.probeValid, b.probeValid) and same(a.probeNEligible, b.probeNEligible)
        and same(a.probeCrit, b.probeCrit) and same(a.probeGap, b.probeGap)
        and same(a.coefTol, b.coefTol) and same(a.shareTol, b.shareTol)
        and same(a.critTol, b.critTol) and same(a.minValid, b.minValid));
endp;

proc (1) = sameCheap(struct quaidsStabilityDiagOut a, struct quaidsStabilityDiagOut b);
    retp(same(a.status, b.status) and (a.statusLabel $== b.statusLabel)
        and same(a.applicable, b.applicable) and same(a.outsideEvidence, b.outsideEvidence)
        and same(a.converged, b.converged) and same(a.atIterCap, b.atIterCap)
        and same(a.resultValid, b.resultValid) and same(a.critValid, b.critValid)
        and same(a.historyCaution, b.historyCaution) and same(a.tailRatio, b.tailRatio)
        and same(a.iterFracCaution, b.iterFracCaution) and same(a.iterFrac, b.iterFrac));
endp;

/* the multi-start contract that holds for every result */
proc (1) = shapeOk(struct quaidsStabilityMultiStartOut ms);
    local ok;
    ok = rows(ms.armConverged) == 8 and rows(ms.armValid) == 8 and rows(ms.armIterations) == 8
        and rows(ms.armCrit) == 8 and rows(ms.armCluster) == 8 and rows(ms.armCoefDist) == 8
        and rows(ms.armShareDist) == 8;
    ok = ok and (ms.startStable == 0 or ms.startStable == 1) and not scalmiss(ms.startStable);
    ok = ok and ms.critTol == .12 and ms.coefTol == .05 and ms.shareTol == .001 and ms.minValid == 2;
    ok = ok and (ms.statusLabel $== _quaidsStabLabel(ms.status, 1));
    /* startStable = 1 only with status 0 or 6 */
    if ms.startStable == 1;
        ok = ok and (ms.status == 0 or ms.status == 6);
    endif;
    retp(ok);
endp;

struct quaidsOut qM;
struct quaidsOut qA;
struct quaidsOut qN;
struct quaidsOut qL;
struct quaidsOut qQ;
struct quaidsOut qQ5;
struct quaidsOut qQ23;
struct quaidsOut qH0;
struct quaidsControl ctlLA;
struct quaidsControl ctlQ;
struct quaidsControl ctlLoose;
struct quaidsControl ctlH0;
struct quaidsControl ctlB0;

nanv = __INFp - __INFp;
mv = miss(0, 0);
{ critTol, coefTol, shareTol, minValid } = _quaidsStabConstants();

/* ==========================================================================
   A. Pure classifier and helper checks
   ========================================================================== */

call check(critTol == .12 and coefTol == .05 and shareTol == .001 and minValid == 2,
    "A1: frozen constants critTol 0.12, coefTol 0.05, shareTol 1e-3, minValid 2");

call check(_quaidsStabLabel(0, 0) $== "NO-CAUTION" and _quaidsStabLabel(0, 1) $== "START-STABLE-OBSERVED"
    and _quaidsStabLabel(1, 1) $== "NOT-CONVERGED" and _quaidsStabLabel(2, 0) $== "INVALID-RESULT"
    and _quaidsStabLabel(3, 1) $== "INVALID-CRITERION" and _quaidsStabLabel(4, 1) $== "DOMINATED"
    and _quaidsStabLabel(5, 1) $== "MULTIPLE-SOLUTIONS" and _quaidsStabLabel(6, 0) $== "CAUTION"
    and _quaidsStabLabel(7, 1) $== "NOT-ITERATED" and _quaidsStabLabel(8, 1) $== "PROBE-FAILED",
    "A2: status vocabulary 0-8 and the tier-specific success labels");

call check(_quaidsStabFinite(1|2) == 1 and _quaidsStabFinite(1|mv) == 0 and _quaidsStabFinite(1|nanv) == 0
    and _quaidsStabFinite(1|__INFp) == 0 and _quaidsStabFinite(-__INFp) == 0 and _quaidsStabFinite({}) == 0
    and _quaidsStabFinite("a") == 0,
    "A3: finiteness predicate rejects missing, NaN, +-Inf, empty and strings");

/* dominance: strict at critTol */
call check(_quaidsStabDominated(.12, critTol) == 0, "A4: critGap == critTol is NOT dominated (strict edge)");
call check(_quaidsStabDominated(.12 + 1e-12, critTol) == 1, "A5: critGap just above critTol is dominated");
call check(scalmiss(_quaidsStabDominated(mv, critTol)) and scalmiss(_quaidsStabDominated(nanv, critTol))
    and scalmiss(_quaidsStabDominated(__INFp, critTol)),
    "A6: missing, NaN or infinite critGap gives missing dominance, never 0 or 1");

/* distinctness: strict at coefTol and shareTol, u row excluded */
ngT = 4;
bA = zeros(ngT, 2);
bB = bA;
bB[2, 1] = .05;
sA = zeros(1, 2);
call check(_quaidsStabDistinct(bA, bB, sA, sA, ngT, 2, coefTol, shareTol) == 0,
    "A7: coefficient difference == coefTol is not distinct (strict edge)");
bB[2, 1] = .05 + 1e-9;
call check(_quaidsStabDistinct(bA, bB, sA, sA, ngT, 2, coefTol, shareTol) == 1,
    "A8: coefficient difference just above coefTol is distinct");
bB = bA;
bB[ngT, .] = 100*ones(1, 2);
call check(_quaidsStabDistinct(bA, bB, sA, sA, ngT, 2, coefTol, shareTol) == 0,
    "A9: the u row (last row) never makes two candidates distinct");
sB = sA;
sB[2] = .001;
call check(_quaidsStabDistinct(bA, bA, sA, sB, ngT, 2, coefTol, shareTol) == 0,
    "A10: share difference == shareTol is not distinct (strict edge)");
sB[2] = .001 + 1e-12;
call check(_quaidsStabDistinct(bA, bA, sA, sB, ngT, 2, coefTol, shareTol) == 1,
    "A11: share difference just above shareTol alone makes candidates distinct");

/* clustering: single linkage, invalid arms excluded, numbered by lowest arm */
vld = ones(8, 1);
dst = ones(8, 8) - eye(8);
dst[1, 2] = 0; dst[2, 1] = 0;
dst[2, 3] = 0; dst[3, 2] = 0;
{ cl, nc } = _quaidsStabClusters(vld, dst);
call check(nc == 6 and cl[1] == 1 and cl[2] == 1 and cl[3] == 1 and cl[4] == 2 and cl[8] == 6,
    "A12: single linkage chains 1~2~3 into one cluster although 1 and 3 are distinct");
vld = ones(8, 1);
dst = zeros(8, 8);
vld[3] = 0;
vld[6] = 0;
dst[3, .] = ones(1, 8);
dst[., 3] = ones(8, 1);
{ cl, nc } = _quaidsStabClusters(vld, dst);
call check(nc == 1 and scalmiss(cl[3]) and scalmiss(cl[6]) and cl[1] == 1 and cl[8] == 1,
    "A13: invalid arms get a missing cluster and are never linked or counted");
vld = zeros(8, 1);
vld[5] = 1;
vld[7] = 1;
dst = ones(8, 8);
{ cl, nc } = _quaidsStabClusters(vld, dst);
call check(nc == 2 and cl[5] == 1 and cl[7] == 2 and scalmiss(cl[1]),
    "A14: clusters are numbered by their lowest valid arm");
{ cl, nc } = _quaidsStabClusters(zeros(8, 1), dst);
call check(scalmiss(nc) and ismiss(cl) and rows(cl) == 8, "A15: no valid arm gives missing nClusters");

/* best criterion: ties to lowest source, invalid arms never read */
vld = ones(8, 1);
cr = -5*ones(8, 1);
cr[3] = -4;
cr[6] = -4;
{ cb, src } = _quaidsStabBest(vld, cr, 0, mv);
call check(cb == -4 and src == 3, "A16: exact tie between arms goes to the lowest arm");
{ cb, src } = _quaidsStabBest(vld, cr, 1, -4);
call check(cb == -4 and src == 3, "A17: arm-probe tie goes to the arm (arms 1..8 before the probe)");
{ cb, src } = _quaidsStabBest(vld, cr, 1, -3);
call check(cb == -3 and src == 9, "A18: a strictly higher probe criterion is source 9");
{ cb, src } = _quaidsStabBest(vld, cr, 0, 100);
call check(cb == -4 and src == 3, "A19: an invalid probe (probeValid 0) is never compared");
vld[2] = 0;
vld[4] = 0;
vld[5] = 0;
cr[2] = nanv;
cr[4] = __INFp;
cr[5] = mv;
{ cb, src } = _quaidsStabBest(vld, cr, 0, mv);
call check(cb == -4 and src == 3, "A20: NaN, +Inf and missing criteria on invalid arms never reach the summary");
{ cb, src } = _quaidsStabBest(zeros(8, 1), cr, 0, mv);
call check(scalmiss(cb) and scalmiss(src), "A21: no valid candidate gives missing critBest and bestSource");

/* multi-start status: every precedence branch */
/* args: notIterated, c1, resultValid, critValid, dominated, nClusters, probeValid, nValid, nArms */
call check(_quaidsStabMultiStatus(1, 1, 0, 0, 1, 2, 0, 0, 8) == 7, "A22: NOT-ITERATED precedes everything");
call check(_quaidsStabMultiStatus(0, 1, 0, 0, 1, 2, 0, 0, 8) == 1, "A23: NOT-CONVERGED precedes 2-8");
call check(_quaidsStabMultiStatus(0, 0, 0, 0, 1, 2, 0, 0, 8) == 2, "A24: INVALID-RESULT precedes 3-8");
call check(_quaidsStabMultiStatus(0, 0, 1, 0, 1, 2, 0, 0, 8) == 3, "A25: INVALID-CRITERION precedes 4-8");
call check(_quaidsStabMultiStatus(0, 0, 1, 1, 1, 2, 0, 3, 8) == 4, "A26: DOMINATED precedes MULTIPLE-SOLUTIONS, PROBE-FAILED, CAUTION");
call check(_quaidsStabMultiStatus(0, 0, 1, 1, 0, 2, 0, 3, 8) == 5, "A27: MULTIPLE-SOLUTIONS precedes PROBE-FAILED and CAUTION");
call check(_quaidsStabMultiStatus(0, 0, 1, 1, 0, 1, 0, 3, 8) == 8, "A28: PROBE-FAILED precedes CAUTION");
call check(_quaidsStabMultiStatus(0, 0, 1, 1, 0, 1, 1, 7, 8) == 6, "A29: an invalid arm with one cluster is CAUTION");
call check(_quaidsStabMultiStatus(0, 0, 1, 1, 0, 1, 1, 8, 8) == 0, "A30: all arms valid, one cluster, probe valid: success");
call check(_quaidsStabMultiStatus(0, 0, 1, 1, mv, 1, 1, 8, 8) == 0
    and _quaidsStabMultiStatus(0, 0, 1, 1, nanv, mv, 1, 8, 8) == 0,
    "A31: missing/NaN dominance and missing nClusters never trigger 4 or 5");

/* startStable formula */
/* args: status, dominated, nClusters, nValid, minValid, probeValid */
call check(_quaidsStabStartStable(0, 0, 1, 8, 2, 1) == 1, "A32: success gives startStable 1");
call check(_quaidsStabStartStable(6, 0, 1, 7, 2, 1) == 1, "A33: CAUTION with nValid >= minValid gives startStable 1");
call check(_quaidsStabStartStable(6, 0, 1, 1, 2, 1) == 0, "A34: nValid < minValid gives startStable 0");
call check(_quaidsStabStartStable(4, 1, 1, 8, 2, 1) == 0 and _quaidsStabStartStable(5, 0, 2, 8, 2, 1) == 0
    and _quaidsStabStartStable(8, 0, 1, 8, 2, 0) == 0,
    "A35: DOMINATED, MULTIPLE-SOLUTIONS and PROBE-FAILED give startStable 0");
call check(_quaidsStabStartStable(1, 0, 1, 8, 2, 1) == 0 and _quaidsStabStartStable(2, 0, 1, 8, 2, 1) == 0
    and _quaidsStabStartStable(3, 0, 1, 8, 2, 1) == 0 and _quaidsStabStartStable(7, 0, 1, 8, 2, 1) == 0,
    "A36: status 1, 2, 3, 7 always give startStable 0");
call check(_quaidsStabStartStable(0, mv, 1, 8, 2, 1) == 0 and _quaidsStabStartStable(0, 0, mv, 8, 2, 1) == 0
    and _quaidsStabStartStable(0, 0, 1, mv, 2, 1) == 0,
    "A37: a missing input gives startStable 0, never missing");

/* cheap status precedence: notIterated, c1, resultValid, critValid, soft */
call check(_quaidsStabCheapStatus(1, 1, 0, 0, 1) == 7 and _quaidsStabCheapStatus(0, 1, 0, 0, 1) == 1
    and _quaidsStabCheapStatus(0, 0, 0, 0, 1) == 2 and _quaidsStabCheapStatus(0, 0, 1, 0, 1) == 3
    and _quaidsStabCheapStatus(0, 0, 1, 1, 1) == 6 and _quaidsStabCheapStatus(0, 0, 1, 1, 0) == 0,
    "A38: cheap precedence 7, 1, 2, 3, 6, 0");

/* C3b tail ratio */
h = seqa(1, 1, 3)~(1|.5|.25);
call check(abs(_quaidsStabTailRatio(h) - .5) < 1e-15, "A39: tailRatio is the geometric-mean step ratio");
e = 2^(-seqa(1, 1, 15));
e[4] = 100;
h = seqa(1, 1, 15)~e;
call check(abs(_quaidsStabTailRatio(h) - .5) < 1e-14,
    "A40: tailRatio uses only the last min(10, K-1) ratios (an early jump is ignored)");
call check(scalmiss(_quaidsStabTailRatio(seqa(1, 1, 2)~(1|.5))) and scalmiss(_quaidsStabTailRatio(0))
    and scalmiss(_quaidsStabTailRatio(ones(5, 3))) and scalmiss(_quaidsStabTailRatio(seqa(1, 1, 3)~(1|0|.25)))
    and scalmiss(_quaidsStabTailRatio(seqa(1, 1, 3)~(1|mv|.25))),
    "A41: tailRatio missing for K < 3, scalar history, cols /= 2, a zero ratio or a missing error");

/* starts: deterministic, 16 recipes, recipe 1 = Stone, recipe 11/13 sign flips */
bS = reshape(seqa(.1, .1, 7*5), 7, 5);
st1 = _quaidsStabAllStarts(bS, 1, 4, 0);
st2 = _quaidsStabAllStarts(bS, 1, 4, 0);
call check(same(st1, st2) and rows(st1) == 16*7 and same(st1[1:7, .], bS)
    and same(st1[10*7+2:10*7+5, .], -bS[2:5, .]) and same(st1[12*7+6, .], -bS[6, .]),
    "A42: 16 reproducible starts; recipe 1 is Stone, recipes 11 and 13 flip gamma and beta");
call check(_quaidsStabArmRecipe(1) == 0 and _quaidsStabArmRecipe(2) == 0 and _quaidsStabArmRecipe(3) == 2
    and _quaidsStabArmRecipe(4) == 5 and _quaidsStabArmRecipe(5) == 9 and _quaidsStabArmRecipe(6) == 11
    and _quaidsStabArmRecipe(7) == 13 and _quaidsStabArmRecipe(8) == 14,
    "A43: arms 3..8 use recipes 2, 5, 9, 11, 13, 14 (D1's R8)");


/* ==========================================================================
   B. Cheap tier
   ========================================================================== */

aCtl = quaidsControlCreate;
aCtl.linear = 1;
aCtl.maxiter = 100;
aCtl.err = .0001;
aCtl.homogenous = 1;

/* AIDS dev seed 7: converged, correct, 15 iterations */
{ w7, i7, p7, x7, z7, t7 } = _quaidsSyntheticDGP(3000, 7, 0, 1);
qA = quaidsFit(w7, i7, p7, x7, z7, aCtl);
d = quaidsStabilityDiagnostics(qA);
call check(d.status == 0 and d.statusLabel $== "NO-CAUTION" and d.applicable == 1 and d.outsideEvidence == 0
    and d.converged == 1 and d.atIterCap == 0 and d.resultValid == 1 and d.critValid == 1
    and d.historyCaution == 0 and d.iterFracCaution == 0,
    "B1: AIDS dev seed 7 (converged, correct) gives NO-CAUTION");
call check(d.iterFrac == 15/100 and same(d.tailRatio, _quaidsStabTailRatio(qA.iterHistory))
    and abs(d.tailRatio - 0.43275691897785229) < 1e-12,
    "B2: tailRatio (= D1 tailRho) and iterFrac are computed and reported for AIDS");

/* AIDS soft signals are inert */
qM = qA;
qM.iterations = 90;
d = quaidsStabilityDiagnostics(qM);
call check(d.status == 0 and d.iterFracCaution == 0 and d.iterFrac == .9,
    "B3: AIDS iterFrac 0.9 is reported but never sets CAUTION");
qM = qA;
qM.iterHistory = seqa(1, 1, 5)~(1|.95|.95^2|.95^3|.95^4);
d = quaidsStabilityDiagnostics(qM);
call check(d.status == 0 and d.historyCaution == 0 and abs(d.tailRatio - .95) < 1e-12,
    "B4: AIDS tailRatio 0.95 is reported but never sets CAUTION");

/* C2 integrity on mutated copies */
qM = qA;
qM.homogB[2, 1] = nanv;
d = quaidsStabilityDiagnostics(qM);
call check(d.status == 2 and d.statusLabel $== "INVALID-RESULT" and d.resultValid == 0,
    "B5: NaN in homogB gives INVALID-RESULT");
qM = qA;
qM.bestB[1, 1] = __INFp;
d = quaidsStabilityDiagnostics(qM);
call check(d.status == 2 and d.resultValid == 0, "B6: Inf in bestB gives INVALID-RESULT");
qM = qA;
qM.symValid = 0;
d = quaidsStabilityDiagnostics(qM);
call check(d.status == 2 and d.resultValid == 0, "B7: homogenous = 1 with symValid = 0 gives INVALID-RESULT");
qM = qA;
qM.homogCrit = mv;
d = quaidsStabilityDiagnostics(qM);
call check(d.status == 3 and d.statusLabel $== "INVALID-CRITERION" and d.critValid == 0 and d.resultValid == 1,
    "B8: missing homogCrit gives INVALID-CRITERION");
qM.homogCrit = nanv;
d = quaidsStabilityDiagnostics(qM);
call check(d.status == 3 and d.critValid == 0, "B9: NaN homogCrit gives INVALID-CRITERION");
qM = qA;
qM.converged = 0;
qM.homogB[2, 1] = nanv;
qM.homogCrit = mv;
d = quaidsStabilityDiagnostics(qM);
call check(d.status == 1 and d.converged == 0 and d.resultValid == 0 and d.critValid == 0,
    "B10: NOT-CONVERGED takes precedence; the invalid-result and invalid-criterion facts stay visible");
qM = qA;
qM.iterations = qM.maxiter;
d = quaidsStabilityDiagnostics(qM);
call check(d.status == 1 and d.converged == 1 and d.atIterCap == 1,
    "B11: iterations == maxiter gives NOT-CONVERGED even with converged == 1 (C1)");
qM = qA;
qM.homogenous = 0;
qM.symValid = 0;
d = quaidsStabilityDiagnostics(qM);
call check(d.status == 0 and d.outsideEvidence == 1 and d.resultValid == 1,
    "B12: homogenous = 0 is flagged outsideEvidence (not rejected); symValid not required");
qM = qA;
qM.weighted = 1;
d = quaidsStabilityDiagnostics(qM);
call check(d.status == 0 and d.outsideEvidence == 1, "B13: a weighted fit is flagged outsideEvidence");

/* AIDS dev seed 1: never converges at maxiter 100 */
{ w1, i1, p1, x1, z1, t1 } = _quaidsSyntheticDGP(3000, 1, 0, 1);
qN = quaidsFit(w1, i1, p1, x1, z1, aCtl);
d = quaidsStabilityDiagnostics(qN);
call check(qN.converged == 0 and d.status == 1 and d.statusLabel $== "NOT-CONVERGED" and d.atIterCap == 1,
    "B14: AIDS dev seed 1 (never converged) gives NOT-CONVERGED");

/* LA-AIDS */
ctlLA = aCtl;
ctlLA.maxiter = 1;
qL = quaidsFit(w7, i7, p7, x7, z7, ctlLA);
d = quaidsStabilityDiagnostics(qL);
call check(d.status == 7 and d.statusLabel $== "NOT-ITERATED" and d.applicable == 0 and d.outsideEvidence == 0
    and scalmiss(d.converged) and scalmiss(d.resultValid) and scalmiss(d.tailRatio) and scalmiss(d.iterFrac),
    "B15: LA-AIDS gives NOT-ITERATED without error; non-applicable fields are missing");

/* QUAIDS soft signals */
ctlQ = aCtl;
ctlQ.linear = 0;
{ w14, i14, p14, x14, z14, t14 } = _quaidsSyntheticDGP(3000, 14, 1, 1);
qQ = quaidsFit(w14, i14, p14, x14, z14, ctlQ);
d = quaidsStabilityDiagnostics(qQ);
call check(d.status == 0 and d.historyCaution == 0 and d.iterFracCaution == 0,
    "B16: QUAIDS dev seed 14 (22 iterations, correct) gives NO-CAUTION");
qM = qQ;
qM.iterations = 81;
d = quaidsStabilityDiagnostics(qM);
call check(d.status == 6 and d.statusLabel $== "CAUTION" and d.iterFracCaution == 1,
    "B17: QUAIDS iterFrac 0.81 > 0.8 gives CAUTION (C4)");
qM.iterations = 80;
d = quaidsStabilityDiagnostics(qM);
call check(d.status == 0 and d.iterFracCaution == 0, "B18: QUAIDS iterFrac exactly 0.8 is not flagged (strict)");
qM = qQ;
qM.iterHistory = seqa(1, 1, 5)~(1|.95|.95^2|.95^3|.95^4);
d = quaidsStabilityDiagnostics(qM);
call check(d.status == 6 and d.historyCaution == 1, "B19: QUAIDS tailRatio 0.95 > 0.9 gives CAUTION (C3b)");
qM.iterHistory = seqa(1, 1, 5)~(1|.9|.81|.729|.6561);
d = quaidsStabilityDiagnostics(qM);
call check(d.status == 0 and d.historyCaution == 0 and abs(d.tailRatio - .9) < 1e-12,
    "B20: QUAIDS tailRatio of 0.9 is not flagged (strict)");
qM.iterHistory = 0;
d = quaidsStabilityDiagnostics(qM);
call check(d.status == 0 and scalmiss(d.tailRatio) and d.historyCaution == 0,
    "B21: a missing tailRatio never flags");

/* real QUAIDS dev fits that D1 records as soft-flagged */
{ w5, i5, p5, x5, z5, t5 } = _quaidsSyntheticDGP(3000, 5, 1, 1);
qQ5 = quaidsFit(w5, i5, p5, x5, z5, ctlQ);
d = quaidsStabilityDiagnostics(qQ5);
call check(qQ5.iterations == 91 and d.status == 6 and d.iterFracCaution == 1,
    "B22: QUAIDS dev seed 5 (91 iterations) gives CAUTION from C4");
{ w23, i23, p23, x23, z23, t23 } = _quaidsSyntheticDGP(3000, 23, 1, 1);
qQ23 = quaidsFit(w23, i23, p23, x23, z23, ctlQ);
d = quaidsStabilityDiagnostics(qQ23);
call check(qQ23.iterations == 65 and d.status == 6 and d.historyCaution == 1 and d.iterFracCaution == 0
    and abs(d.tailRatio - 0.91960291330923205) < 1e-12,
    "B23: QUAIDS dev seed 23 (tail ratio 0.92) gives CAUTION from C3b");

d1c = quaidsStabilityDiagnostics(qQ23);
d2c = quaidsStabilityDiagnostics(qQ23);
call check(sameCheap(d1c, d2c), "B24: the cheap tier is deterministic");


/* ==========================================================================
   C. Multi-start tier
   ========================================================================== */

/* LA-AIDS: nothing run */
ms = quaidsStabilityMultiStart(w7, i7, p7, x7, z7, ctlLA);
call check(shapeOk(ms) and ms.status == 7 and ms.statusLabel $== "NOT-ITERATED" and ms.applicable == 0
    and ms.startStable == 0 and ms.nArms == 0 and ms.probeRun == 0 and ms.probeValid == 0
    and ismiss(ms.armConverged) and scalmiss(ms.critUser) and ms.outsideEvidence == 0,
    "C1: LA-AIDS gives NOT-ITERATED, nothing is fitted, no error");

/* non-convergence */
ms = quaidsStabilityMultiStart(w1, i1, p1, x1, z1, aCtl);
call check(shapeOk(ms) and ms.status == 1 and ms.statusLabel $== "NOT-CONVERGED" and ms.startStable == 0
    and ms.nArms == 1 and ms.armConverged[1] == 0 and ms.armIterations[1] == 100
    and ismiss(ms.armConverged[2:8]) and ms.probeRun == 0 and ms.probeValid == 0
    and scalmiss(ms.nClusters) and scalmiss(ms.dominated),
    "C2: AIDS dev seed 1 gives NOT-CONVERGED after arm 1; restarts and probe not run");
call check(abs(ms.critUser - (-7.9843407058481297)) < 1e-10,
    "C3: critUser of the non-converged fit equals D1 (seed 1) within 1e-10");

/* unique stable solution: AIDS dev seed 7 */
rndseed 424242;
r1 = rndn(5, 1);
rndseed 424242;
msA = quaidsStabilityMultiStart(w7, i7, p7, x7, z7, aCtl);
r2 = rndn(5, 1);
call check(r1 == r2, "C4: the caller's rndseed/rndn stream is unaffected by a multi-start call");
call check(shapeOk(msA) and msA.status == 0 and msA.statusLabel $== "START-STABLE-OBSERVED" and msA.startStable == 1
    and msA.applicable == 1 and msA.outsideEvidence == 0 and msA.nArms == 8 and msA.nConverged == 8
    and msA.nValid == 8 and msA.nClusters == 1 and msA.dominated == 0 and msA.probeRun == 1
    and msA.probeValid == 1 and msA.probeNEligible == 16 and sumc(msA.armCluster .== 1) == 8,
    "C5: AIDS dev seed 7 (unique solution) gives START-STABLE-OBSERVED, one cluster of 8");
call check(abs(msA.critUser - (-5.5137811354522652)) < 1e-10 and abs(msA.probeCrit - (-5.5119609971053452)) < 1e-8
    and msA.critGap < msA.critTol and msA.critGap > 0 and msA.bestSource == 9
    and msA.armIterations[1] == 15 and msA.armCoefDist[1] == 0 and msA.armShareDist[1] == 0,
    "C6: AIDS seed 7 critUser and probeCrit reproduce D1; gap within critTol");
rndseed 999;
msB = quaidsStabilityMultiStart(w7, i7, p7, x7, z7, aCtl);
call check(sameMulti(msA, msB), "C7: two calls are bit-identical, whatever the global RNG state");
msW0 = quaidsStabilityMultiStart(w7, i7, p7, x7, z7, aCtl, 0);
call check(sameMulti(msA, msW0), "C8: explicit weight = 0 is identical to omitting weight");

/* dominated: AIDS dev seed 15 (structurally wrong, every restart agrees) */
{ w15, i15, p15, x15, z15, t15 } = _quaidsSyntheticDGP(3000, 15, 0, 1);
ms = quaidsStabilityMultiStart(w15, i15, p15, x15, z15, aCtl);
call check(shapeOk(ms) and ms.status == 4 and ms.statusLabel $== "DOMINATED" and ms.dominated == 1
    and ms.startStable == 0 and ms.nClusters == 1 and ms.nValid == 8 and ms.bestSource == 9,
    "C9: AIDS dev seed 15 (wrong, single cluster) gives DOMINATED via the probe");
call check(abs(ms.critUser - (-7.7543062815199919)) < 1e-10 and abs(ms.probeCrit - (-5.5259950992245095)) < 1e-8
    and abs(ms.critGap - ms.probeGap) < 1e-15 and ms.critGap > 2,
    "C10: AIDS seed 15 critUser and probeCrit reproduce D1 (gap 2.23)");

/* multiple distinct converged solutions: AIDS dev seed 3 with a loose caller err */
{ w3, i3, p3, x3, z3, t3 } = _quaidsSyntheticDGP(3000, 3, 0, 1);
ctlLoose = aCtl;
ctlLoose.err = .1;
ms = quaidsStabilityMultiStart(w3, i3, p3, x3, z3, ctlLoose);
call check(shapeOk(ms) and ms.status == 5 and ms.statusLabel $== "MULTIPLE-SOLUTIONS" and ms.nClusters >= 2
    and ms.dominated == 0 and ms.startStable == 0 and ms.nValid == 8 and ms.armCluster[1] == 1
    and maxc(ms.armCluster) == ms.nClusters,
    "C11: AIDS dev seed 3 with err = 0.1 gives MULTIPLE-SOLUTIONS (distinct converged endpoints)");
ms = quaidsStabilityMultiStart(w3, i3, p3, x3, z3, aCtl);
call check(ms.status == 0 and ms.startStable == 1 and ms.nClusters == 1,
    "C12: the same seed at the evidence err = 1e-4 is one cluster (START-STABLE-OBSERVED)");

/* QUAIDS: unique stable, dominated, and invalid arms never compared */
ms = quaidsStabilityMultiStart(w14, i14, p14, x14, z14, ctlQ);
call check(shapeOk(ms) and ms.status == 0 and ms.startStable == 1 and ms.nValid == 8 and ms.nClusters == 1
    and abs(ms.critUser - (-5.42914704614856)) < 1e-10 and abs(ms.probeCrit - (-5.4235861058576722)) < 1e-8,
    "C13: QUAIDS dev seed 14 gives START-STABLE-OBSERVED and reproduces D1");
{ w10, i10, p10, x10, z10, t10 } = _quaidsSyntheticDGP(3000, 10, 1, 1);
ms = quaidsStabilityMultiStart(w10, i10, p10, x10, z10, ctlQ);
call check(shapeOk(ms) and ms.status == 4 and ms.dominated == 1 and ms.startStable == 0
    and abs(ms.critUser - (-12.762550557991464)) < 1e-10 and abs(ms.probeCrit - (-5.4958684116821352)) < 1e-8,
    "C14: QUAIDS dev seed 10 (wrong) gives DOMINATED and reproduces D1");
{ wq3, iq3, pq3, xq3, zq3, tq3 } = _quaidsSyntheticDGP(3000, 3, 1, 1);
ms = quaidsStabilityMultiStart(wq3, iq3, pq3, xq3, zq3, ctlQ);
badArm = ms.armValid .== 0;
bestOk = ms.bestSource == 9;
if not bestOk;
    bestOk = ms.armValid[ms.bestSource] == 1;
endif;
call check(shapeOk(ms) and ms.status == 4 and ms.nArms == 8 and ms.nValid == 4 and sumc(badArm) == 4
    and ismiss(selif(ms.armCluster, badArm)) and bestOk,
    "C15: QUAIDS dev seed 3 has 4 invalid arms: counted, missing cluster, never the best source");
call check(ms.nConverged == 4 and ms.nClusters == 1 and ms.critBest >= maxc(selif(ms.armCrit, ms.armValid .== 1)),
    "C16: QUAIDS seed 3: invalid (non-converged) arms are excluded from clusters and from critBest");

/* configurations outside the evidence envelope: run, flag, PROBE-FAILED */
ctlH0 = aCtl;
ctlH0.homogenous = 0;
ms = quaidsStabilityMultiStart(w7, i7, p7, x7, z7, ctlH0);
qH0 = quaidsFit(w7, i7, p7, x7, z7, ctlH0);
call check(shapeOk(ms) and ms.status == 8 and ms.statusLabel $== "PROBE-FAILED" and ms.startStable == 0
    and ms.outsideEvidence == 1 and ms.probeRun == 0 and ms.probeValid == 0 and scalmiss(ms.probeCrit)
    and ms.nValid == 8 and ms.nClusters == 1 and ms.dominated == 0,
    "C17: homogenous = 0 runs, is flagged outsideEvidence, and gives PROBE-FAILED (probe not run)");
call check(abs(ms.critUser - qH0.homogCrit) < 1e-5,
    "C18: homogenous = 0 critExact agrees with quaidsFit's own homogCrit at the fixed point");
wt = .5 + seqa(0, 1, rows(w7))/rows(w7);
ms = quaidsStabilityMultiStart(w7, i7, p7, x7, z7, aCtl, wt);
call check(shapeOk(ms) and ms.status == 8 and ms.startStable == 0 and ms.outsideEvidence == 1
    and ms.probeRun == 0 and ms.probeValid == 0 and ms.nArms == 8,
    "C19: a sampling weight runs, is flagged outsideEvidence, and gives PROBE-FAILED");
ctlB0 = aCtl;
ctlB0.b0 = qL.homogB;
ms = quaidsStabilityMultiStart(w7, i7, p7, x7, z7, ctlB0);
call check(shapeOk(ms) and ms.outsideEvidence == 1 and ms.probeRun == 1 and ms.probeValid == 1
    and ms.status == 0 and ms.startStable == 1 and abs(ms.probeCrit - msA.probeCrit) < 1e-15,
    "C20: a user b0 is flagged outsideEvidence but the probe still runs from the Stone fit");

d = quaidsStabilityDiagnostics(qH0);
call check(d.outsideEvidence == 1, "C21: cheap tier flags the homogenous = 0 fit outsideEvidence");


print "";
if nfail == 0;
    print "ALL " $+ ftocv(ncheck, 1, 0) $+ " CHECKS PASSED";
else;
    print "" $+ ftocv(nfail, 1, 0) $+ " CHECKS FAILED";
endif;
