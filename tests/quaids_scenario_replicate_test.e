/*
** quaids_scenario_replicate_test.e
**
** D-C4.3 (dev/SCENARIO_ENGINE_DESIGN.md sections 3.5c, 4.5, 7.2): full
** replication by refit and reaggregation. Slow (refits quaidsFit() once
** per replicate or draw): run_source_tests.ps1 skips it with
** -SkipBootstrap.
**   I7  frequency weights: quaidsFit() with integer weights m_h against
**       the fit on the data with row h duplicated m_h times. Holds for
**       iterated AIDS and QUAIDS (1e-8); FAILS for LA-AIDS because the
**       Stone index uses unweighted mean shares -- documented here, and
**       the reason the bootstrap refits on explicitly duplicated rows.
**   I6  refit on, every replicate column equal to the base weight:
**       seRep = 0 exactly. (I6 with b fixed against R svrepdesign is in
**       quaids_incidence_test.e.)
**   Failure bookkeeping: an effN-deficient replicate column is dropped,
**       counted, excluded from repUsed, and > 10% failures set repWarning.
**   JKn refit-and-reaggregate run on the fixture design.
**   Bootstrap: fixed seed reproducible; equals an independent
**       reconstruction (same draws, duplicated-row refits, hand-computed
**       variance); percentile intervals ordered.
**   T9  exogenous mode through the replication loop.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_scenario_replicate_test.e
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

/* rows of 1..H repeated mult[h] times */
proc (1) = dupIndex(mult);
    local idx, k, sel;
    idx = {};
    k = 1;
    do while k <= maxc(mult);
        sel = selif(seqa(1, 1, rows(mult)), mult .>= k);
        if not scalmiss(sel);
            idx = idx | sel;
        endif;
        k = k + 1;
    endo;
    retp(idx);
endp;

struct quaidsControl aC;
struct quaidsControl aL;
struct quaidsSurveyDesign des;
struct quaidsSurveyDesign desJ;
struct quaidsScenario sc;

hh = _qsfHouseholds();
H = rows(hh);
s = hh[., 6];
des = _qsfDesign(hh);
grp = quaidsWeightedQuantileGroups(hh[., 13], s, 10);
sc = _qsfScenario(3, hh);

print "--- I7: frequency weights vs duplicated rows ---";
sd = 5;
mult = ceil(rndus(600, 1, sd)*4) - 1;
idx = dupIndex(mult);
m = 1;
do while m <= 3;
    if m == 3;
        { w, zi, pr, tx, instr, bT } = quaidsScenarioFixture(2, .01, 99);
    else;
        { w, zi, pr, tx, instr, bT } = quaidsScenarioFixture(1, .01, 99);
    endif;
    w = w[1:600, .];
    zi = zi[1:600, .];
    pr = pr[1:600, .];
    tx = tx[1:600];
    instr = instr[1:600];
    aC = quaidsControlCreate();
    aC.alpha0 = _qsfAlpha0();
    aC.linear = (m < 3);
    aC.maxiter = 1 + 99*(m > 1);
    aC.err = 1e-8;
    q1 = quaidsFit(w, zi, pr, tx, instr, aC, mult);
    q2 = quaidsFit(w[idx, .], zi[idx, .], pr[idx, .], tx[idx], instr[idx], aC);
    dB = maxc(maxc(abs(q1.bestB - q2.bestB)));
    print "" $+ "   " $+ q1.model $+ ": max |bestB(weighted) - bestB(duplicated)| = " $+ ftos(dB, "%*.*le", 1, 3);
    if m == 1;
        call check(q1.converged == 1 and q2.converged == 1 and dB > 1e-8, "I7 LA-AIDS: weighted fit is NOT the duplicated-row fit (Stone index uses unweighted mean shares) -- documented; the bootstrap refits duplicated rows");
    else;
        call check(q1.converged == 1 and q2.converged == 1 and dB < 1e-8, "I7 " $+ q1.model $+ ": weighted fit equals the duplicated-row fit (1e-8)");
    endif;
    m = m + 1;
endo;

{ w, zi, pr, tx, instr, bT } = quaidsScenarioFixture(1, .02, 2024);
aL = quaidsControlCreate();
aL.alpha0 = _qsfAlpha0();
aL.linear = 1;
aL.maxiter = 1;

print "--- I6: replicate columns equal to the base weight give seRep = 0 ---";
rep0 = quaidsScenarioReplicateFit(w, zi, pr, tx, instr, aL, sc, pr, grp, des, s.*ones(1, 4), 1, method="same");
call check(rep0.nCompleted == 4 and maxc(maxc(abs(rep0.cvSeRep~rep0.evSeRep))) == 0, "I6: refit on, base weight in every column: seRep = 0 exactly");
call check(rep0.repMethod $== "same" and rep0.seParamSource $== "bestV" and _qsAllFinite(rep0.cvSeParam~rep0.cvSeDesign), "replication output also carries seParam (bestV) and seDesign");

print "--- failure bookkeeping ---";
f = 1 + .2*rndus(H, 5, sd);
rw = s.*f;
bad = zeros(H, 1);
bad[1:5] = s[1:5];
rw = rw[., 1:2]~bad~rw[., 3:5];
repF = quaidsScenarioReplicateFit(w, zi, pr, tx, instr, aL, sc, pr, grp, des, rw, .2*ones(6, 1));
call check(repF.nRequested == 6 and repF.nCompleted == 5 and repF.nFailed == 1, "an effN-deficient replicate column is dropped and counted");
call check(repF.repUsed == (1|2|4|5|6) and repF.repWarning == 1, "repUsed lists the replicates used; > 10% failures set repWarning");
call check(_qsAllFinite(repF.cvSeRep[., 1:4]) and minc(minc(repF.cvSeRep[., 1:4])) > 0, "seRep finite and positive with a failed replicate dropped");

print "--- JKn refit and reaggregate ---";
{ repW, scl } = _qsfJKnWeights(hh);
desJ = des;
desJ.fpc = 0;
repJ = quaidsScenarioReplicateFit(w, zi, pr, tx, instr, aL, sc, pr, grp, desJ, repW, scl, method="JKn");
call check(repJ.nCompleted == 50 and repJ.nFailed == 0 and repJ.repWarning == 0, "JKn: all 50 delete-one-PSU refits complete");
call check(_qsAllFinite(repJ.cvSeRep~repJ.evSeRep) and minc(minc(repJ.cvSeRep[., 1:4])) > 0, "JKn: seRep finite and positive");
print "   All row, CV mean: estimate, seParam, seDesign, seRep (not combined):";
print repJ.cv[11, 2]~repJ.cvSeParam[11, 2]~repJ.cvSeDesign[11, 2]~repJ.cvSeRep[11, 2];
call printQuaidsIncidence(repJ);

print "--- bootstrap ---";
B = 5;
bt1 = quaidsScenarioBootstrapFit(w, zi, pr, tx, instr, aL, sc, pr, grp, des, B, seed=4321);
bt2 = quaidsScenarioBootstrapFit(w, zi, pr, tx, instr, aL, sc, pr, grp, des, B, seed=4321);
call check(bt1.nCompleted == B and bt1.repMethod $== "bootstrap", "bootstrap: all draws complete");
call check(maxc(maxc(abs(bt1.cvSeRep - bt2.cvSeRep))) == 0 and maxc(maxc(abs(bt1.cvCiLow - bt2.cvCiLow))) == 0, "bootstrap: fixed seed is reproducible");
call check(minc(minc(bt1.cvCiHigh[., 1:4] - bt1.cvCiLow[., 1:4])) > 0, "bootstrap: percentile intervals ordered");

/* independent reconstruction of the same draws */
rw = _qsBootstrapWeights(des, H, B, 4321, "test");
q0 = quaidsFit(w, zi, pr, tx, instr, aL, s);
hw0 = quaidsHouseholdWelfareFit(q0.bestB, zi, pr, sc, tx, aL);
inc0 = quaidsWelfareIncidence(hw0, des, grp);
dv = zeros(11, 1);
bI = 1;
do while bI <= B;
    mb = round(rw[., bI]./s);
    idx = dupIndex(mb);
    qb = quaidsFit(w[idx, .], zi[idx, .], pr[idx, .], tx[idx], instr[idx], aL, s[idx]);
    hwb = quaidsHouseholdWelfareFit(qb.bestB, zi, pr, sc, tx, aL);
    incb = quaidsWelfareIncidence(hwb, quaidsSurveyDesignCreate(rw[., bI] + (rw[., bI] .== 0)*1e-300), grp);
    /* households with zero draws: weight 1e-300 contributes nothing to the sums */
    dv = dv + (incb.cv[., 2] - inc0.cv[., 2])^2;
    bI = bI + 1;
endo;
seHand = sqrt(dv/(B - 1));
call check(maxc(abs(seHand - bt1.cvSeRep[., 2])./seHand) < 1e-8, "bootstrap seRep (CV mean) equals an independent reconstruction: same draws, duplicated-row refits, sum (theta_r - theta)^2/(B-1)");
mb = round(rw./s);
call check(maxc(maxc(abs(rw - s.*mb))) < 1e-9*maxc(s) and minc(minc(mb)) >= 0, "bootstrap weights are base weight times integer PSU multiplicities");
str = hh[., 2];
psu = hh[., 3];
okS = 1;
okP = 1;
upAll = unique(psu);
bI = 1;
do while bI <= B;
    sI = 1;
    do while sI <= 4;
        ii = indexcat(str, sI);
        up = unique(psu[ii]);
        okS = okS and sumc(mb[ii, bI])/40 == rows(up);
        sI = sI + 1;
    endo;
    j = 1;
    do while j <= 50;
        ii = indexcat(psu, upAll[j]);
        okP = okP and maxc(mb[ii, bI]) == minc(mb[ii, bI]);
        j = j + 1;
    endo;
    bI = bI + 1;
endo;
call check(okS and okP, "bootstrap draws n_s PSUs within each stratum; whole PSUs share one multiplicity");

print "--- T9: exogenous mode ---";
aX = quaidsSetExpenditureMode(aL, "exogenous");
repX = quaidsScenarioReplicateFit(w, zi, pr, tx, instr, aX, sc, pr, grp, des, rw[., 1:3] + (rw[., 1:3] .== 0).*s*.01, .5);
call check(repX.nCompleted == 3 and _qsAllFinite(repX.cvSeRep), "T9: exogenous-mode replication completes (inner refits silent)");

print;
if nfail == 0;
    print "" $+ "ALL " $+ ftos(ncheck, "%*.*lf", 1, 0) $+ " CHECKS PASSED";
else;
    print "" $+ ftos(nfail, "%*.*lf", 1, 0) $+ " CHECKS FAILED";
endif;
