/*
** timing_h10000.e -- D-C4.4 timing on H = 10,000 households
** (dev/SCENARIO_ENGINE_DESIGN.md section 11, D-C4.4 row).
**
** DESCRIPTIVE ONLY. The design prespecifies no timing threshold, so this
** script makes no pass/fail decision and the numbers support no
** performance claim in any public document.
**
** Sample: the 2,000-household D-C4.3 fixture stacked five times
** (copies c = 0..4). Strata are kept; PSU codes are offset by 1000*c (so
** every copy adds new PSUs: 50, 60, 75, 65 per stratum); the stratum PSU
** population counts (fpc) are multiplied by 5 so they stay above the number
** of sampled PSUs; survey weights are divided by 5 (population totals
** unchanged); log expenditure of copies 1..4 gets a small jitter
** (0.01 * N(0,1), seed 4401) so the weighted deciles have no ties. Prices,
** shifters and the scenarios are those of the fixture.
**
** Shares for the estimation steps are generated on the stacked sample from
** the fixture's true parameters with the same rule as
** quaidsScenarioFixture() (tests/quaidsscenariofixtures.src; noise sd .02,
** a strong valid instrument), seeds 4402 (LA-AIDS) and 4403 (QUAIDS).
**
** Timed blocks (wall clock from hsec, 10 ms resolution), per model:
**   T1 quaidsHouseholdWelfareFit, true coefficients, scenario S2
**      (exact CV/EV, CV1, CV2 with per-household elasticities);
**   T2 quaidsWelfareIncidence on the T1 output (10 weighted deciles,
**      strata/PSU/FPC seDesign);
**   T3 quaidsFit, IV mode with the survey weights (estimation only);
**   T4 quaidsWelfareIncidenceFit from the estimated fit (household
**      welfare + seParam from bestV + seDesign), scenario S2;
**   T5 quaidsScenarioWorkflowFit end to end (estimation, workflow
**      diagnostics, household welfare, incidence, seParam), scenario S3;
**   T6 (LA-AIDS only) quaidsScenarioReplicateFit, refit and reaggregate,
**      delete-one-PSU JKn over all 250 PSUs, scenario S2.
** Each block runs once untimed (warm-up), then nrep = 11 times (T6:
** nrepRep = 5). In T1-T4 one repetition is ninner = 10 back-to-back calls
** and the reported value is their mean (hsec has 10 ms resolution, so a
** single call of a few ms would not be resolved). One output line per
** timed repetition: "TIMING,<model>,<block>,<rep>,<seconds per call>".
**
** Run from the tests/ directory (source tree, nothing installed):
**   tgauss -b -x ../dev/experiments/dc4_4_validation/timing_h10000.e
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

/* Shares on a household matrix hh from the fixture's true parameters,
   same rule as quaidsScenarioFixture(). Returns { w, z, P, lnx, instr, b }. */
proc (6) = _tmShares(hh, model, noise, seed);
    local H, Z, P, lnx, b, alpha0, AL, G, be, la, wbar, it, lx, w, e,
        instr, a_p;
    H = rows(hh);
    Z = ones(H, 1)~hh[., 7:8];
    P = hh[., 9:12];
    lnx = hh[., 13];
    alpha0 = _qsfAlpha0();
    if model == 1;
        b = _qsfParams(1);
        b[1, .] = b[1, .] - alpha0*b[8, .];
    else;
        b = _qsfParams(2);
    endif;
    AL = Z*b[1:3, .];
    G = b[4:7, .];
    be = b[8, .];
    e = noise*rndns(H, 3, seed);
    e = e - meanc(e)';
    e = e~(-sumr(e));
    instr = lnx + .2*rndns(H, 1, seed);
    if model == 1;
        wbar = meanc(AL + P*G + (lnx - alpha0).*be)';
        it = 1;
        do while it <= 50;
            lx = lnx - P*wbar';
            w = AL + P*G + lx.*be + e;
            wbar = meanc(w)';
            it = it + 1;
        endo;
    else;
        la = b[9, .];
        a_p = alpha0 + sumr(AL.*P) + .5*sumr((P*G).*P);
        lx = lnx - a_p;
        w = AL + P*G + lx.*be + ((lx^2)./exp(P*be')).*la + e;
    endif;
    retp(w, hh[., 7:8], P, lnx, instr, b);
endp;

proc 0 = _tmLine(model, blk, r, sec);
    print "" $+ "TIMING," $+ model $+ "," $+ blk $+ "," $+ ftos(r, "%*.*lf", 1, 0) $+ "," $+ ftos(sec, "%*.*lf", 1, 4);
endp;

struct quaidsControl aC;
struct quaidsControl aW;
struct quaidsSurveyDesign des;
struct quaidsSurveyDesign desJ;
struct quaidsScenario sc2;
struct quaidsScenario sc3;
struct quaidsHHWelfareOut hw;
struct quaidsIncidenceOut inc;
struct quaidsIncidenceOut incF;
struct quaidsIncidenceOut rep;
struct quaidsOut q;
struct quaidsScenarioWorkflowOut wo;

nrep = 11;
nrepRep = 5;
ninner = 10;

h0 = _qsfHouseholds();
hh = h0;
c = 1;
do while c <= 4;
    hc = h0;
    hc[., 3] = hc[., 3] + 1000*c;
    hc[., 4] = hc[., 4] + 1000*c;
    hc[., 1] = hc[., 1] + 2000*c;
    hh = hh|hc;
    c = c + 1;
endo;
H = rows(hh);
sdJ = 4401;
hh[2001:H, 13] = hh[2001:H, 13] + .01*rndns(H - 2000, 1, sdJ);
hh[., 5] = 5*hh[., 5];
hh[., 6] = hh[., 6]/5;
s = hh[., 6];
des = _qsfDesign(hh);
desJ = des;
desJ.fpc = 0;
grp = quaidsWeightedQuantileGroups(hh[., 13], s, 10);
sc2 = _qsfScenario(2, hh);
sc3 = _qsfScenario(3, hh);
{ repW, scl } = _qsfJKnWeights(hh);

print "" $+ "H = " $+ ftos(H, "%*.*lf", 1, 0) $+ "; PSUs = " $+ ftos(rows(unique(hh[., 3])), "%*.*lf", 1, 0) $+ "; strata = " $+ ftos(rows(unique(hh[., 2])), "%*.*lf", 1, 0) $+ "; distinct lnx = " $+ ftos(rows(unique(hh[., 13])), "%*.*lf", 1, 0) $+ "; JKn replicates = " $+ ftos(cols(repW), "%*.*lf", 1, 0);
print "" $+ "nrep = " $+ ftos(nrep, "%*.*lf", 1, 0) $+ " (T1-T5; T1-T4 mean of " $+ ftos(ninner, "%*.*lf", 1, 0) $+ " calls each), " $+ ftos(nrepRep, "%*.*lf", 1, 0) $+ " (T6); one untimed warm-up per block";

m = 1;
do while m <= 2;
    aC = quaidsControlCreate();
    if m == 1;
        mname = "LA-AIDS";
        aC.alpha0 = 0;
        aC.linear = 1;
        aC.maxiter = 1;
        { w, zi, pr, tx, instr, bT } = _tmShares(hh, 1, .02, 4402);
    else;
        mname = "QUAIDS";
        aC.alpha0 = _qsfAlpha0();
        aC.linear = 0;
        aC.maxiter = 100;
        { w, zi, pr, tx, instr, bT } = _tmShares(hh, 2, .02, 4403);
    endif;

    /* T1 and T2: true coefficients. */
    r = 0;
    do while r <= nrep;
        t0 = hsec;
        j = 1;
        do while j <= ninner;
            hw = quaidsHouseholdWelfareFit(bT, zi, pr, sc2, tx, aC);
            j = j + 1;
        endo;
        t1 = hsec;
        j = 1;
        do while j <= ninner;
            inc = quaidsWelfareIncidence(hw, des, grp);
            j = j + 1;
        endo;
        t2 = hsec;
        if r > 0;
            call _tmLine(mname, "T1_householdWelfare", r, (t1 - t0)/100/ninner);
            call _tmLine(mname, "T2_incidence", r, (t2 - t1)/100/ninner);
        endif;
        r = r + 1;
    endo;
    print "" $+ "  " $+ mname $+ " T1 check: households " $+ ftos(hw.nobs, "%*.*lf", 1, 0) $+ ", invalid " $+ ftos(sumc(hw.valid .== 0), "%*.*lf", 1, 0) $+ "; All-row mean CV " $+ ftos(inc.cv[11, 2], "%*.*lf", 1, 4);

    /* T3 and T4: estimation, then incidence from the fit. */
    r = 0;
    do while r <= nrep;
        t0 = hsec;
        j = 1;
        do while j <= ninner;
            q = quaidsFit(w, zi, pr, tx, instr, aC, s);
            j = j + 1;
        endo;
        t1 = hsec;
        j = 1;
        do while j <= ninner;
            incF = quaidsWelfareIncidenceFit(q.bestB, q.bestV, zi, pr, sc2, tx, aC, des, grp);
            j = j + 1;
        endo;
        t2 = hsec;
        if r > 0;
            call _tmLine(mname, "T3_quaidsFit", r, (t1 - t0)/100/ninner);
            call _tmLine(mname, "T4_incidenceFit", r, (t2 - t1)/100/ninner);
        endif;
        r = r + 1;
    endo;
    print "" $+ "  " $+ mname $+ " T3 check: converged " $+ ftos(q.converged, "%*.*lf", 1, 0) $+ "; T4 All-row mean CV est/true " $+ ftos(incF.cv[11, 2], "%*.*lf", 1, 4) $+ "/" $+ ftos(inc.cv[11, 2], "%*.*lf", 1, 4) $+ ", seParam " $+ ftos(incF.cvSeParam[11, 2], "%*.*lf", 1, 4);

    /* T5: workflow end to end. */
    r = 0;
    do while r <= nrep;
        t0 = hsec;
        wo = quaidsScenarioWorkflowFit(w, zi, pr, tx, instr, aC, sc3, des, grp);
        t1 = hsec;
        if r > 0;
            call _tmLine(mname, "T5_scenarioWorkflow", r, (t1 - t0)/100);
        endif;
        r = r + 1;
    endo;
    print "" $+ "  " $+ mname $+ " T5 check: postValid " $+ ftos(wo.postValid, "%*.*lf", 1, 0) $+ ", All-row mean CV (S3) " $+ ftos(wo.inc.cv[11, 2], "%*.*lf", 1, 4);

    /* T6: replication with refit, LA-AIDS only. */
    if m == 1;
        r = 0;
        do while r <= nrepRep;
            t0 = hsec;
            rep = quaidsScenarioReplicateFit(w, zi, pr, tx, instr, aC, sc2, pr, grp, desJ, repW, scl, method="JKn");
            t1 = hsec;
            if r > 0;
                call _tmLine(mname, "T6_replicateJKn250", r, (t1 - t0)/100);
            endif;
            r = r + 1;
        endo;
        print "" $+ "  " $+ mname $+ " T6 check: completed " $+ ftos(rep.nCompleted, "%*.*lf", 1, 0) $+ " of " $+ ftos(rep.nRequested, "%*.*lf", 1, 0) $+ ", failed " $+ ftos(rep.nFailed, "%*.*lf", 1, 0) $+ "; All-row mean CV seRep " $+ ftos(rep.cvSeRep[11, 2], "%*.*lf", 1, 4);
    endif;
    m = m + 1;
endo;
print "TIMING DONE";
