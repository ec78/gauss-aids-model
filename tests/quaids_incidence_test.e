/*
** quaids_incidence_test.e
**
** D-C4.3 (dev/SCENARIO_ENGINE_DESIGN.md section 8.1): aggregation and
** incidence.
**   groups  weighted quantile groups: equal weight shares, the tie rule,
**           k = 1, agreement with the Python reference.
**   R1      every group statistic and se_design against the independent
**           Python reference (scenario_reference_groups.csv): 1e-8 rel on
**           points, 1e-6 rel on SEs, aids and quaids, S1-S5.
**   R2      se against R `survey` (r_survey_reference.csv) for the main
**           design (strata, PSU, fpc), without fpc, singleton-PSU
**           "certainty" and "centered" (R lonely.psu = "adjust"), and the
**           JKn replicate formula with b fixed (I6 test hook).
**   I3      aggregation identities and weight scaling.
**   K4      census (fpc = 1): seDesign = 0 exactly; group totals equal a
**           hand-computed population sum.
**   I2      seParam of a one-household group equals quaidsWelfareFit()'s
**           seCV/seEV (bestV) and quaidsWorkflowScenarioFit()'s
**           seCVRobust/seEVRobust (robust covariance, 0.6.1), 1e-8 rel.
**   v = 0 gives missing seParam (TVP case); vSource is echoed.
**   T9      exogenous-mode fit through quaidsWelfareIncidenceFit().
**   Printing runs.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_incidence_test.e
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

/* |a - b| <= tol*|b|, or both within 1e-14 of each other (exact zeros). */
proc (1) = closeTo(a, b, tol);
    retp(abs(a - b) <= tol*abs(b) or abs(a - b) <= 1e-14);
endp;

proc (1) = statIndex(st);
    if st $== "total"; retp(1); endif;
    if st $== "mean"; retp(2); endif;
    if st $== "ratio"; retp(3); endif;
    if st $== "meanratio"; retp(4); endif;
    if st $== "lossshare"; retp(5); endif;
    if st $== "nsample"; retp(6); endif;
    if st $== "popweight"; retp(7); endif;
    if st $== "weightshare"; retp(8); endif;
    retp(0);
endp;

proc (1) = measureIndex(m);
    if m $== "cv"; retp(1); endif;
    if m $== "ev"; retp(2); endif;
    if m $== "cv1"; retp(3); endif;
    if m $== "cv2"; retp(4); endif;
    if m $== "revenue"; retp(5); endif;
    if m $== "excessburden"; retp(6); endif;
    retp(0);
endp;

struct quaidsControl aA;
struct quaidsControl aQ;
struct quaidsControl aC;
struct quaidsControl aL;
struct quaidsScenario sc;
struct quaidsSurveyDesign des;
struct quaidsSurveyDesign desD;
struct quaidsSurveyDesign des1;
struct quaidsSurveyDesign des2;
struct quaidsSurveyDesign desC;
struct quaidsSurveyDesign desF;
struct quaidsControl aQ2;
struct quaidsHHWelfareOut hw;
struct quaidsIncidenceOut inc;
struct quaidsIncidenceOut inc2;

hh = _qsfHouseholds();
H = rows(hh);
alpha0 = _qsfAlpha0();
intcpt = hh[., 7:8];
P0 = hh[., 9:12];
lnx = hh[., 13];
x = exp(lnx);
s = hh[., 6];
aA = quaidsControlCreate();
aA.alpha0 = alpha0;
aA.linear = 1;
aA.maxiter = 50;
aQ = aA;
aQ.linear = 0;

print "--- weighted quantile groups ---";
grp = quaidsWeightedQuantileGroups(lnx, s, 10);
shr = zeros(10, 1);
g = 1;
do while g <= 10;
    shr[g] = sumc(s .* (grp .== g))/sumc(s);
    g = g + 1;
endo;
call check(maxc(abs(shr - .1)) <= maxc(s)/sumc(s), "deciles: realised weight shares within one household's weight of 1/10");
call check(minc(grp) == 1 and maxc(grp) == 10 and rows(unique(grp)) == 10, "deciles: groups 1..10 all present");
call check(maxc(lnx[indexcat(grp, 3)]) < minc(lnx[indexcat(grp, 4)]), "deciles are ordered in y");
yt = 1|2|2|2|3|4;
wt = ones(6, 1);
gtie = quaidsWeightedQuantileGroups(yt, wt, 2);
call check(gtie == (1|1|1|1|2|2), "tie rule: ties at a cut point stay in the lower group (y = 1,2,2,2,3,4; k = 2)");
gtie = quaidsWeightedQuantileGroups(yt, 10|1|1|1|1|1, 2);
call check(gtie == (1|2|2|2|2|2), "weighted cut point: one heavy household (weight 10 of 15) fills the lower group");
gtie = quaidsWeightedQuantileGroups(yt, 1|1|1|1|1|10, 2);
call check(gtie == ones(6, 1), "weighted cut point at the heaviest value: it stays in the lower group, the upper group is empty");
call check(quaidsWeightedQuantileGroups(yt, wt, 1) == ones(6, 1), "k = 1: a single group");
call check(quaidsWeightedQuantileGroups(yt, wt, 4) == (1|1|1|1|3|4), "k = 4 on y = 1,2,2,2,3,4: the tied value spans a cut point, so group 2 is empty (documented rule)");

print "--- R1: group statistics and se_design against the Python reference ---";
/* mine: rows (combo-1)*11 + row, combo = (m-1)*5 + k; columns 1-30 stats
   of cv, ev, cv1, cv2, revenue, excessburden; 31 nsample; 32 popweight;
   33 weightshare; 34-38 cv seDesign; 39-43 ev seDesign. */
des = _qsfDesign(hh);
mine = zeros(110, 43);
m = 1;
do while m <= 2;
    if m == 1;
        b = _qsfParams(1);
        aC = aA;
    else;
        b = _qsfParams(2);
        aC = aQ;
    endif;
    k = 1;
    do while k <= 5;
        hw = quaidsHouseholdWelfareFit(b, intcpt, P0, _qsfScenario(k, hh), lnx, aC);
        inc = quaidsWelfareIncidence(hw, des, grp);
        r0 = ((m-1)*5 + k - 1)*11;
        mine[r0+1:r0+11, .] = inc.cv~inc.ev~inc.cv1~inc.cv2~inc.revenue~inc.excessBurden~inc.nSample~inc.popWeight~inc.weightShare~inc.cvSeDesign~inc.evSeDesign;
        k = k + 1;
    endo;
    m = m + 1;
endo;

ref = csvReadSA("fixtures/scenario/scenario_reference_groups.csv", 2);
nPt = 0;
nSe = 0;
badPt = 0;
badSe = 0;
worstPt = 0;
worstSe = 0;
i = 1;
do while i <= rows(ref);
    m = 1 + (ref[i, 1] $== "quaids");
    k = stof(strsect(ref[i, 2], 2, 1));
    g = stof(ref[i, 3]);
    mi = measureIndex(ref[i, 4]);
    si = statIndex(ref[i, 5]);
    row = ((m-1)*5 + k - 1)*11 + g + 11*(g == 0);
    if mi == 0;
        col = 30 + si - 5;
    else;
        col = 5*(mi-1) + si;
    endif;
    v = stof(ref[i, 6]);
    nPt = nPt + 1;
    if not closeTo(mine[row, col], v, 1e-8);
        badPt = badPt + 1;
    endif;
    worstPt = maxc(worstPt | abs(mine[row, col] - v)/maxc(abs(v) | 1e-300));
    if strlen(ref[i, 7]) > 0;
        v = stof(ref[i, 7]);
        col = 33 + 5*(mi-1) + si;
        nSe = nSe + 1;
        if not closeTo(mine[row, col], v, 1e-6);
            badSe = badSe + 1;
        endif;
        if v /= 0;
            worstSe = maxc(worstSe | abs(mine[row, col] - v)/abs(v));
        endif;
    endif;
    i = i + 1;
endo;
print "" $+ "   " $+ ftos(nPt, "%*.*lf", 1, 0) $+ " point values, max rel diff " $+ ftos(worstPt, "%*.*le", 1, 3) $+ "; " $+ ftos(nSe, "%*.*lf", 1, 0) $+ " se_design values, max rel diff " $+ ftos(worstSe, "%*.*le", 1, 3);
call check(nPt == 2970 and badPt == 0, "R1: all 2970 group statistics agree with the Python reference (1e-8 rel)");
call check(nSe == 1100 and badSe == 0, "R1: all 1100 se_design values agree with the Python reference (1e-6 rel)");

print "--- R2: design SEs against R survey ---";
/* mineR rows ((combo-1)*5 + design-1)*11 + row; columns 1-5 cv stats,
   6-10 ev stats, 11-15 cv se, 16-20 ev se. Designs: 1 main, 2 nofpc,
   3 lonely_certainty, 4 lonely_adjust, 5 jkn (seRep with b fixed). */
{ repW, scl } = _qsfJKnWeights(hh);
mineR = zeros(550, 20);
m = 1;
do while m <= 2;
    if m == 1;
        b = _qsfParams(1);
        aC = aA;
    else;
        b = _qsfParams(2);
        aC = aQ;
    endif;
    k = 1;
    do while k <= 5;
        hw = quaidsHouseholdWelfareFit(b, intcpt, P0, _qsfScenario(k, hh), lnx, aC);
        dsn = 1;
        do while dsn <= 5;
            desD = _qsfDesign(hh);
            if dsn == 2 or dsn == 5;
                desD.fpc = 0;
            elseif dsn == 3;
                desD.psu = hh[., 4];
                desD.singletonPSU = "certainty";
            elseif dsn == 4;
                desD.psu = hh[., 4];
                desD.singletonPSU = "centered";
            endif;
            inc = quaidsWelfareIncidence(hw, desD, grp);
            if dsn == 5;
                inc = _qsRepLoop(inc, hw, b, intcpt, grp, aC, repW, scl, "JKn", 0, 0, 0, 0, 0, 0, 0, s, "test");
                inc.cvSeDesign = inc.cvSeRep;
                inc.evSeDesign = inc.evSeRep;
            endif;
            r0 = (((m-1)*5 + k - 1)*5 + dsn - 1)*11;
            mineR[r0+1:r0+11, .] = inc.cv~inc.ev~inc.cvSeDesign~inc.evSeDesign;
            dsn = dsn + 1;
        endo;
        k = k + 1;
    endo;
    m = m + 1;
endo;
call check(inc.repMethod $== "JKn" and inc.nRequested == 50 and inc.nCompleted == 50 and inc.nFailed == 0 and inc.repUsed == seqa(1, 1, 50), "I6 hook: JKn loop with b fixed completes all 50 replicates");

refR = csvReadSA("fixtures/scenario/r_survey_reference.csv", 2);
bad = zeros(5, 2);
cnt = zeros(5, 1);
worst = zeros(5, 2);
i = 1;
do while i <= rows(refR);
    m = 1 + (refR[i, 1] $== "quaids");
    k = stof(strsect(refR[i, 2], 2, 1));
    dn = refR[i, 3];
    dsn = 1*(dn $== "main") + 2*(dn $== "nofpc") + 3*(dn $== "lonely_certainty") + 4*(dn $== "lonely_adjust") + 5*(dn $== "jkn");
    g = stof(refR[i, 4]);
    mi = measureIndex(refR[i, 5]);
    si = statIndex(refR[i, 6]);
    row = (((m-1)*5 + k - 1)*5 + dsn - 1)*11 + g + 11*(g == 0);
    v = stof(refR[i, 7]);
    se = stof(refR[i, 8]);
    cnt[dsn] = cnt[dsn] + 1;
    if not closeTo(mineR[row, 5*(mi-1) + si], v, 1e-8);
        bad[dsn, 1] = bad[dsn, 1] + 1;
    endif;
    if not closeTo(mineR[row, 10 + 5*(mi-1) + si], se, 1e-6);
        bad[dsn, 2] = bad[dsn, 2] + 1;
    endif;
    if se /= 0;
        worst[dsn, 2] = maxc(worst[dsn, 2] | abs(mineR[row, 10 + 5*(mi-1) + si] - se)/abs(se));
    endif;
    i = i + 1;
endo;
print "   R survey comparison, per design: rows, point mismatches, se mismatches, max se rel diff";
print cnt~bad~worst[., 2];
call check(cnt[1] == 1100 and bad[1, .] == 0~0, "R2 main design (strata, PSU, fpc counts): points 1e-8 and SEs 1e-6 agree with R survey");
call check(cnt[2] == 1100 and bad[2, .] == 0~0, "R2 design without fpc agrees with R survey");
call check(cnt[3] == 1100 and bad[3, .] == 0~0, "R2 singleton-PSU stratum, singletonPSU = certainty, agrees with R lonely.psu = certainty");
call check(cnt[4] == 1100 and bad[4, .] == 0~0, "R2 singleton-PSU stratum, singletonPSU = centered, agrees with R lonely.psu = adjust");
call check(cnt[5] == 1100 and bad[5, .] == 0~0, "R2/I6 JKn replicate variance with b fixed agrees with R svrepdesign (mse = TRUE)");

print "--- I3: aggregation identities ---";
b = _qsfParams(2);
hw = quaidsHouseholdWelfareFit(b, intcpt, P0, _qsfScenario(3, hh), lnx, aQ);
inc = quaidsWelfareIncidence(hw, des, grp);
call check(abs(sumc(inc.cv[1:10, 1]) - inc.cv[11, 1]) <= 1e-12*abs(inc.cv[11, 1]) and abs(sumc(inc.revenue[1:10, 1]) - inc.revenue[11, 1]) <= 1e-12*abs(inc.revenue[11, 1]), "I3: group totals sum to the overall total (CV, revenue)");
call check(abs(sumc(inc.weightShare[1:10]) - 1) < 1e-14 and inc.weightShare[11] == 1 and abs(sumc(inc.cv[1:10, 5]) - 1) < 1e-12, "I3: weight shares and loss shares sum to 1");
call check(abs(inc.cv[11, 3] - inc.cv[11, 1]/sumc(s.*x)) <= 1e-14*inc.cv[11, 3] and abs(inc.cv[11, 2] - inc.cv[11, 1]/sumc(s)) <= 1e-12*inc.cv[11, 2], "I3: ratio of totals = T/X and mean = T/N");
call check(maxc(abs(inc.excessBurden[., 1] - (inc.cv[., 1] - inc.revenue[., 1]))./abs(inc.cv[., 1])) < 1e-12, "I3: excess burden total = CV total - revenue total");
des2 = des;
des2.weight = 3.5*s;
inc2 = quaidsWelfareIncidence(hw, des2, grp);
call check(maxc(abs(inc2.cv[., 1] - 3.5*inc.cv[., 1])./abs(inc.cv[., 1])) < 1e-12 and maxc(abs(inc2.cvSeDesign[., 1] - 3.5*inc.cvSeDesign[., 1])./inc.cvSeDesign[., 1]) < 1e-10, "I3: scaling weights by c scales totals and their seDesign by c");
call check(maxc(maxc(abs(inc2.cv[., 2:5] - inc.cv[., 2:5])./abs(inc.cv[., 2:5]))) < 1e-12 and maxc(maxc(abs(inc2.cvSeDesign[1:10, 2:5] - inc.cvSeDesign[1:10, 2:5])./inc.cvSeDesign[1:10, 2:5])) < 1e-10, "I3: means, ratios and loss shares (and their seDesign) are scale-invariant");
inc0 = quaidsWelfareIncidence(hw, des, 0);
call check(rows(inc0.cv) == 1 and inc0.nGroups == 0 and maxc(abs(inc0.cv - inc.cv[11, .])') < 1e-14*abs(inc.cv[11, 1]) and maxc(abs(inc0.cvSeDesign - inc.cvSeDesign[11, .])') < 1e-10*inc.cvSeDesign[11, 1], "grp = 0: only the All row, identical to the All row with groups");
grpR = 7*grp - 3;
incR = quaidsWelfareIncidence(hw, des, grpR);
call check(maxc(maxc(abs(incR.cv - inc.cv))) == 0 and incR.groupCode[1:10] == 7*seqa(1, 1, 10) - 3 and scalmiss(incR.groupCode[11]), "arbitrary group coding: same table, codes echoed, All row code missing");

print "--- invalid households are excluded and reported ---";
lnxB = lnx;
lnxB[5] = 800;
hwB = quaidsHouseholdWelfareFit(b, intcpt, P0, _qsfScenario(1, hh), lnxB, aQ);
incB = quaidsWelfareIncidence(hwB, des, grp);
gB = grp[5];
call check(incB.nExcluded[gB] == 1 and abs(incB.excludedWeightShare[gB] - s[5]/sumc(s.*(grp .== gB))) < 1e-14 and incB.nSample[gB] == sumc(grp .== gB) - 1, "invalid household excluded from its group with the excluded weight share reported");
call check(abs(incB.excludedWeightShare[11] - s[5]/sumc(s)) < 1e-14 and _qsAllFinite(incB.cv~incB.cvSeDesign), "aggregates stay finite with an invalid household excluded");

print "--- K4: census (fpc = 1) ---";
desC = des;
desC.fpc = ones(H, 1);
incC = quaidsWelfareIncidence(hw, desC, grp);
call check(maxc(maxc(abs(incC.cvSeDesign~incC.evSeDesign))) == 0, "K4: fpc = 1 (census, fraction form) gives seDesign = 0 exactly");
desC.fpc = 0*s;
str = hh[., 2];
sI = 1;
do while sI <= 4;
    idx = indexcat(str, sI);
    desC.fpc[idx] = rows(unique(hh[idx, 3]))*ones(rows(idx), 1);
    sI = sI + 1;
endo;
incC2 = quaidsWelfareIncidence(hw, desC, grp);
call check(maxc(maxc(abs(incC2.cvSeDesign))) == 0 and incC2.designFPC == 1, "K4: PSU population count = sampled PSUs (census, count form) gives seDesign = 0 exactly");
hand = zeros(11, 1);
i = 1;
do while i <= H;
    hand[grp[i]] = hand[grp[i]] + s[i]*hw.cv[i];
    hand[11] = hand[11] + s[i]*hw.cv[i];
    i = i + 1;
endo;
call check(maxc(abs(incC.cv[., 1] - hand)./abs(hand)) < 1e-12, "K4: group totals equal the hand-computed population sums");

print "--- design flags and defaults ---";
desN = quaidsSurveyDesignCreate(s);
incN = quaidsWelfareIncidence(hw, desN, grp);
call check(incN.designStrata == 0 and incN.designPSU == 0 and incN.designFPC == 0 and incN.nStrata == 1 and incN.nPSU == H and incN.singletonPSU $== "error", "default design: one stratum, each household its own PSU, no fpc");
call check(inc.designStrata == 1 and inc.designPSU == 1 and inc.designFPC == 1 and inc.nStrata == 4 and inc.nPSU == 50, "fixture design flags: 4 strata, 50 PSUs, fpc");
desF = des;
desF.fpc = des.fpc;
sI = 1;
do while sI <= 4;
    idx = indexcat(str, sI);
    desF.fpc[idx] = rows(unique(hh[idx, 3]))/hh[idx[1], 5]*ones(rows(idx), 1);
    sI = sI + 1;
endo;
incF = quaidsWelfareIncidence(hw, desF, grp);
call check(maxc(maxc(abs(incF.cvSeDesign - inc.cvSeDesign)./inc.cvSeDesign)) < 1e-12, "fpc as a sampling fraction equals fpc as a PSU population count");

print "--- I2: seParam against quaidsWelfareFit / quaidsWorkflowScenarioFit ---";
{ w, zi, pr, tx, instr, bTrue } = quaidsScenarioFixture(1, .02, 77);
aL = aA;
aL.maxiter = 1;
aL.alpha0 = 0;
h0 = 17;
d = .1~0~-.05~.02;
wf = quaidsWorkflowScenarioFit(w, zi, pr, tx, instr, aL, 1|zi[h0, .]', pr[h0, .]', (pr[h0, .] + d)', tx[h0]);
call check(wf.postValid == 1 and wf.welfareRobustValid == 1, "LA-AIDS workflow scenario fit valid (bestV and robust)");
des1 = quaidsSurveyDesignCreate(1);
des1.singletonPSU = "certainty";
sc = quaidsScenarioPrice("d", d);
inc1 = quaidsWelfareIncidenceFit(wf.bestB, wf.bestV, zi[h0, .], pr[h0, .], sc, tx[h0], aL, des1, 0);
call check(closeTo(inc1.cv[1, 1], wf.cv, 1e-12) and closeTo(inc1.ev[1, 1], wf.ev, 1e-12), "I2: one-household total equals the point CV/EV");
call check(closeTo(inc1.cvSeParam[1, 1], wf.seCV, 1e-8) and closeTo(inc1.evSeParam[1, 1], wf.seEV, 1e-8), "I2: seParam (bestV) equals quaidsWelfareFit seCV/seEV (1e-8 rel)");
call check(closeTo(inc1.cvSeParam[1, 2], wf.seCV, 1e-8) and inc1.seParamSource $== "bestV" and inc1.cvSeDesign[1, 1] == 0, "I2: one-household mean has the same seParam; seDesign 0 (certainty singleton)");
incRb = quaidsWelfareIncidenceFit(wf.robustBestB, wf.robustBestV, zi[h0, .], pr[h0, .], sc, tx[h0], aL, des1, 0, vSource="robust");
call check(closeTo(incRb.cvSeParam[1, 1], wf.seCVRobust, 1e-8) and closeTo(incRb.evSeParam[1, 1], wf.seEVRobust, 1e-8) and incRb.seParamSource $== "robust", "I2: seParam (robust covariance, 0.6.1) equals seCVRobust/seEVRobust (1e-8 rel)");
print "" $+ "   seCV " $+ ftos(wf.seCV, "%*.*lf", 1, 6) $+ " vs " $+ ftos(inc1.cvSeParam[1, 1], "%*.*lf", 1, 6) $+ "; robust " $+ ftos(wf.seCVRobust, "%*.*lf", 1, 6) $+ " vs " $+ ftos(incRb.cvSeParam[1, 1], "%*.*lf", 1, 6);

aQ2 = aQ;
aQ2.maxiter = 100;
{ wq, ziq, prq, txq, instrq, bTq } = quaidsScenarioFixture(2, .01, 78);
wfq = quaidsWorkflowScenarioFit(wq, ziq, prq, txq, instrq, aQ2, 1|ziq[h0, .]', prq[h0, .]', (prq[h0, .] + d)', txq[h0]);
if wfq.postValid == 1;
    inc1q = quaidsWelfareIncidenceFit(wfq.bestB, wfq.bestV, ziq[h0, .], prq[h0, .], sc, txq[h0], aQ2, des1, 0);
    incRq = quaidsWelfareIncidenceFit(wfq.robustBestB, wfq.robustBestV, ziq[h0, .], prq[h0, .], sc, txq[h0], aQ2, des1, 0, vSource="robust");
    call check(closeTo(inc1q.cvSeParam[1, 1], wfq.seCV, 1e-8) and closeTo(inc1q.evSeParam[1, 1], wfq.seEV, 1e-8) and closeTo(incRq.cvSeParam[1, 1], wfq.seCVRobust, 1e-8), "I2 QUAIDS: seParam equals seCV/seEV and seCVRobust (1e-8 rel)");
else;
    call check(0, "I2 QUAIDS: workflow fit on the QUAIDS recovery fixture converged");
endif;

print "--- seParam on the full sample ---";
incF = quaidsWelfareIncidenceFit(wf.bestB, wf.bestV, zi, pr, quaidsScenarioPrice("d", d), tx, aL, des, grp);
call check(_qsAllFinite(incF.cvSeParam~incF.evSeParam) and minc(minc(incF.cvSeParam[., 1:4])) > 0, "full-sample seParam finite and positive (totals, means, ratios)");
call check(incF.cvSeParam[11, 5] < 1e-10, "seParam of the All loss share (identically 1) is zero");
incV0 = quaidsWelfareIncidenceFit(wf.bestB, 0, zi, pr, quaidsScenarioPrice("d", d), tx, aL, des, grp);
call check(scalmiss(incV0.cvSeParam[1, 1]) and incV0.seParamSource $== "none" and maxc(maxc(abs(incV0.cvSeDesign - incF.cvSeDesign))) == 0, "v = 0 (e.g. TVP coefficients): seParam missing, source none, seDesign unchanged");

print "--- T9: exogenous mode ---";
aX = quaidsSetExpenditureMode(aL, "exogenous");
qX = quaidsFit(w, zi, pr, tx, instr, aX);
incX = quaidsWelfareIncidenceFit(qX.bestB, qX.bestV, zi, pr, _qsfScenario(3, hh), tx, aX, des, grp);
call check(rows(qX.bestB) == 8 and _qsAllFinite(incX.cv~incX.cvSeParam~incX.cvSeDesign~incX.revenue), "T9: exogenous fit (no u row, with instruments) gives finite incidence and seParam");
qX0 = quaidsFit(w, zi, pr, tx, 0, aX);
incX0 = quaidsWelfareIncidenceFit(qX0.bestB, qX0.bestV, zi, pr, _qsfScenario(3, hh), tx, aX, des, grp);
call check(_qsAllFinite(incX0.cv~incX0.cvSeParam) and maxc(abs(incX0.cv[., 3] - incX.cv[., 3])./incX.cv[., 3]) < 1e-12, "T9: exogenous fit without instruments: same point estimates");

print "--- printing ---";
call printQuaidsIncidence(incF);
call printQuaidsIncidence(inc);
call check(1, "printQuaidsIncidence runs (price and tax scenarios)");

print;
if nfail == 0;
    print "" $+ "ALL " $+ ftos(ncheck, "%*.*lf", 1, 0) $+ " CHECKS PASSED";
else;
    print "" $+ ftos(nfail, "%*.*lf", 1, 0) $+ " CHECKS FAILED";
endif;
