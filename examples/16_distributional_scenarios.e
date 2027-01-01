/*
** 16_distributional_scenarios.e
**
** The distributional scenario engine: exact compensating and equivalent
** variation (CV/EV) for EVERY household of a survey sample, each at its
** own demographics, prices and total expenditure, aggregated into a
** survey-weighted incidence table (who loses how much, by expenditure
** quintile), for a food price rise and a VAT on food.
**
** Two standard errors are reported side by side and never added:
**   seParam  - parameter uncertainty (delta method under a covariance of
**              vec(b); households and weights held fixed)
**   seDesign - design uncertainty of the weighted aggregation (Taylor
**              linearization with strata, PSU and finite-population
**              correction; coefficients held fixed)
** Neither is a total SE, and no coverage claim is made for intervals
** built from them. See docs/METHODOLOGY_NOTES.md ("Distributional
** Welfare and Incidence") and docs/USAGE_GUIDE.md.
**
** The model is LA-AIDS (the Stable tier). Its Stone price index has no
** deflator constant, so the welfare evaluation keeps aCtl.alpha0 = 0 (the
** quaidsControlCreate() default). Iterated AIDS and QUAIDS work the same
** way but stay Experimental: check convergence and the stability
** diagnostics before using their welfare numbers.
**
** Example 15 is the exogenous-expenditure-mode example.
**
** Run from the examples/ directory:
**   tgauss -b -x 16_distributional_scenarios.e
*/

new;
library quaids;

/* ---------------------------------------------------------------------
** 0. Data: a simulated two-stage household survey (generator at the end
**    of this file): 4 strata, 15 sampled PSUs per stratum, 50 households
**    per PSU, regional price variation, two demographic shifters, and
**    expansion weights. fpc holds each stratum's PSU population count.
**    SIMULATED data for demonstration only.
** --------------------------------------------------------------------- */

{ w, intcpt, prices, totexp, instr, sampwt, stratum, psu, fpcCount } = scenarioExampleSurvey(20261226);
H = rows(w);
n = cols(w);

print "Households:" H "  goods:" n "  population represented:" sumc(sampwt);

/* ---------------------------------------------------------------------
** 1. Weighted LA-AIDS fit and its robust covariance
** --------------------------------------------------------------------- */

aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;                     // LA-AIDS; aCtl.alpha0 stays 0
aCtl = quaidsSetHomogeneity(aCtl, 1); // the default, set explicitly
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl, weight=sampwt);
rOut = quaidsRobustFit(qOut, w, prices, totexp, aCtl, clusterId=psu, weight=sampwt);
{ bRobust, vRobust } = quaidsRobustCovariance(qOut, rOut, aCtl);

/* ---------------------------------------------------------------------
** 2. Scenarios (pure builders: no estimation)
** --------------------------------------------------------------------- */

dFood = ln(1.10)~zeros(1, n-1);                         // food +10%
scPrice = quaidsScenarioPrice("Food +10%", dFood);
/* Full pass-through (rho = 1). With rho < 1 part of the tax falls on
   producers, which this partial-equilibrium accounting does not measure,
   so the excess burden CV - revenue can then be negative. */
scVAT = quaidsScenarioAdValorem("VAT 20% on food", zeros(1, n), 0.2~zeros(1, n-1), rho=1);

/* ---------------------------------------------------------------------
** 3. Household welfare: exact CV/EV, first and second order
**    approximations, validity flags (prints nothing)
** --------------------------------------------------------------------- */

hw = quaidsHouseholdWelfareFit(qOut.bestB, intcpt, prices, scPrice, totexp, aCtl);

print "";
print "=== Household welfare, food +10% ===";
print "Invalid households (excluded from aggregates):" hw.nInvalid;
print "  by reason (1 domain, 2 non-finite, 3 shares outside [0,1], 4 curvature):";
print hw.nInvalidByReason';
print "(Invalid households would get missing values and be excluded from";
print "every aggregate, with their weight share reported -- never dropped";
print "silently.)";
v = selif(seqa(1, 1, H), hw.valid);
print "First five valid households: CV, EV, first order, second order";
print hw.cv[v[1:5]]~hw.ev[v[1:5]]~hw.cv1[v[1:5]]~hw.cv2[v[1:5]];

/* ---------------------------------------------------------------------
** 4. Groups and survey design
** --------------------------------------------------------------------- */

grp = quaidsWeightedQuantileGroups(totexp, sampwt, 5);     // weighted quintiles

des = quaidsSurveyDesignCreate(sampwt);
des.strata = stratum;
des.psu = psu;                        // PSU codes are nested in strata
des.fpc = fpcCount;                   // stratum PSU population counts

/* ---------------------------------------------------------------------
** 5. Incidence: seDesign only, then seParam (bestV) next to seDesign
** --------------------------------------------------------------------- */

inc = quaidsWelfareIncidence(hw, des, grp);
print "";
print "=== Incidence from household results (seDesign only) ===";
print "Loss as % of expenditure by quintile (ratio of totals), then All:";
print 100*inc.cv[., 3];
print "Excluded (invalid) weight share by quintile, then All:";
print inc.excludedWeightShare;

incP = quaidsWelfareIncidenceFit(qOut.bestB, qOut.bestV, intcpt, prices, scPrice, totexp, aCtl, des, grp);
call printQuaidsIncidence(incP);

/* Cluster-robust parameter covariance (PSU clusters; valid from QUAIDS
   0.6.1 on), declared as such through vSource. */
incR = quaidsWelfareIncidenceFit(bRobust, vRobust, intcpt, prices, scPrice, totexp, aCtl, des, grp, vSource="robust");
print "seParam of the All-row CV ratio (in % points): bestV" 100*incP.cvSeParam[6, 3] "  robust" 100*incR.cvSeParam[6, 3];

/* ---------------------------------------------------------------------
** 6. One-call workflow: fit, convergence check, VAT incidence with
**    revenue and excess burden
** --------------------------------------------------------------------- */

scOut = quaidsScenarioWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, scVAT, des, grp, clusterId=psu);
call printQuaidsScenarioWorkflow(scOut);

print "VAT: revenue change and excess burden per household (All row):";
print scOut.inc.revenue[6, 2]~scOut.inc.excessBurden[6, 2];
print "";
print "16_distributional_scenarios.e finished";

/*
** scenarioExampleSurvey -- the simulated survey used above. Shares follow
** an LA-AIDS (Stone index) model with known coefficients; log total
** expenditure is exogenous here and instr = totexp + noise is a valid
** instrument (quaidsFit() always instruments total expenditure in its
** default IV mode).
*/
proc (9) = scenarioExampleSurvey(seed);
    local nStr, nPsu, nHH, H, stratum, psu, fpcCount, popPsu, sampwt, z1,
        z2, intcptOut, regionP, prices, totexp, instr, AL, G, be, e, wbar,
        it, lx, w, b0;

    rndseed seed;
    nStr = 4;
    nPsu = 15;                        // sampled PSUs per stratum
    nHH = 50;                         // households per PSU
    H = nStr*nPsu*nHH;
    popPsu = 150|200|120|300;         // PSUs in the population, by stratum

    stratum = vec(reshape(seqa(1, 1, nStr), nPsu*nHH, nStr));
    psu = 100*stratum + ceil(seqa(1, 1, H)/nHH) - nPsu*(stratum - 1);
    fpcCount = popPsu[stratum];
    sampwt = (fpcCount/nPsu) .* (40 + 20*rndu(H, 1));

    z1 = .5*rndns(H, 1, seed);                    // household size, centred
    z2 = (stratum .>= 3);                          // urban strata
    intcptOut = z1~z2;

    regionP = { .05  .00 -.03  .00,
                -.02 .04  .00  .01,
                .03 -.03  .05 -.02,
                .00  .02 -.02  .03 };
    prices = regionP[stratum, .] + .05*rndns(H, 4, seed);
    totexp = 6.8 + .25*z2 + .5*rndns(H, 1, seed);
    instr = totexp + .2*rndns(H, 1, seed);

    /* Coefficients: constant, z1, z2 | gamma (symmetric, rows sum to 0) | beta */
    b0 = { .65 .175 .125 .05,
           .02 -.01 -.005 -.005,
          -.01  .01  .00  .00 };
    G = { .08 -.03 -.03 -.02,
         -.03  .06 -.01 -.02,
         -.03 -.01  .07 -.03,
         -.02 -.02 -.03  .07 };
    be = -.06~.015~.025~.02;
    AL = (ones(H, 1)~intcptOut)*b0;

    e = .02*rndns(H, 3, seed);
    e = e - meanc(e)';
    e = e~(-sumr(e));
    wbar = meanc(AL + prices*G + totexp.*be)';
    it = 1;
    do while it <= 50;
        lx = totexp - prices*wbar';
        w = AL + prices*G + lx.*be + e;
        wbar = meanc(w)';
        it = it + 1;
    endo;
    retp(w, intcptOut, prices, totexp, instr, sampwt, stratum, psu, fpcCount);
endp;
