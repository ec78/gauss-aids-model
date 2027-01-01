new;

/*
** package_public_api_core_only.e
**
** Public release roadmap PR-101 acceptance evidence: "A clean machine
** without QUAIDS or optmt can install and run the core quick start using
** the documented procedure." tests/package_public_api.e (the original
** installed-package release gate) loads `library optmt, quaids;` for its
** own curvature-testing block, so it cannot demonstrate core
** independence from optmt on its own -- this file exists specifically to
** prove that independence, with `optmt` never loaded or referenced
** anywhere in this script.
**
** A genuinely separate file, not a refactor splitting
** package_public_api.e in two: an earlier attempt to issue `library
** quaids;` alone, call quaidsFit() for real, and only THEN add a second
** `library optmt;` statement later in the SAME script (immediately before
** an isolated curvature block) was tested directly and found to break
** compilation of quaids.src's own cross-file references (`error G0025:
** Undefined symbol '_quaidsIVFirstStage'`/`'quaidsElas'`/`'quaidsSlutzky'`)
** -- a real, reproducible GAUSS quirk where a second `library` statement
** appearing anywhere in a script disrupts symbol resolution for an
** earlier `library`-loaded package's own cross-file calls, not something
** to work around by careful within-file ordering.
**
** Deliberately covers a representative slice of core functionality, not
** an exhaustive re-test of package_public_api.e's own ~600 assertions --
** the point is proving `library quaids;` alone is sufficient, not
** re-validating every proc's behavior a second time.
**
** Run this after building/installing the package (see
** scripts/run_release_verification.ps1 -InstallArtifact).
*/

library quaids;

proc (0) = assert_true(ok, msg);
    if not ok;
        errorlog "package_public_api_core_only.e failed: " $+ msg;
        end;
    endif;
endp;

/* Same 5-good synthetic DGP shape as examples/01_basic_estimation.e. */
seed = 204;
tobs = 1000;
N = 5;

al = round(rndns(1, N-1, seed)*10)/10;
al = al~(1-sumc(al'));
al1 = .5*round(rndns(1, N-1, seed)*10)/10;
al1 = al1~(-sumc(al1'));
ga = round(rndns(N-1, N-1, seed)*10)/10;
ga = xpnd(vech(ga));
ga = ga|(-sumc(ga)');
ga = ga~(-sumc(ga'));
be = .5*round(rndns(1, N-1, seed)*10)/10;
be = be~(-sumc(be'));
la = .01*round(rndns(1, N-1, seed)*10)/10;
la = la~(-sumc(la'));
ro = round(rndns(1, N-1, seed)*10)/10;

prices = 1+rndns(tobs, N, seed);
instr = 5+5*rndns(tobs, 1, seed);
intcpt = 2+2*rndns(tobs, 1, seed);
u = .1*rndns(tobs, 1, seed);
totexp = .85*instr + u;
e = 2*rndns(tobs, N-1, seed) + u*ro;
e = e~(-sumc(e'));

a_p = sumc((prices.*(al+intcpt*al1))') + .5*sumc(((prices*ga).*prices)');
lx = totexp - a_p;
b_p = prices*be';
lx2 = (lx^2)./exp(b_p);

w = al + prices*ga + lx*be + e + intcpt*al1 + lx2*la;


/* --- Control struct, including the compatibility setter/getter --- */

aCtl = quaidsControlCreate();
aCtlAlias = getDefaultQuaidsControl();
call assert_true(aCtlAlias.maxiter == aCtl.maxiter, "getDefaultQuaidsControl does not match quaidsControlCreate");
call assert_true(quaidsGetHomogeneity(aCtl) == aCtl.homogenous, "quaidsGetHomogeneity does not match aCtl.homogenous");
aCtl = quaidsSetHomogeneity(aCtl, 1);
call assert_true(aCtl.homogenous == 1, "quaidsSetHomogeneity(aCtl, 1) did not take effect");

aCtl.linear = 0;
aCtl.maxiter = 100;
aCtl.err = .001;


/* --- Preflight, estimation, the legacy wrapper --- */

pOut = quaidsPreflight(w, intcpt, prices, totexp, instr, aCtl);
call assert_true(pOut.n == N and pOut.nobs == tobs, "quaidsPreflight metadata invalid");

qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
call assert_true(qOut.model $== "QUAIDS" and qOut.converged == 1, "quaidsFit did not converge");
call assert_true(qOut.homogeneous == qOut.homogenous, "qOut.homogeneous does not match the deprecated alias");
call printQuaids(qOut);

{ b1, v1, b2, v2 } = quaids(w, intcpt, prices, totexp, instr, aCtl);
call assert_true(maxc(maxc(abs(b2 - qOut.bS))) == 0, "legacy quaids() wrapper does not match quaidsFit()");

shareVars = "W1"$|"W2"$|"W3"$|"W4"$|"W5";
priceVars = "P1"$|"P2"$|"P3"$|"P4"$|"P5";
data = asDF(w[.,1], "W1");
data = dfaddcol(data, "W2", w[.,2]);
data = dfaddcol(data, "W3", w[.,3]);
data = dfaddcol(data, "W4", w[.,4]);
data = dfaddcol(data, "W5", w[.,5]);
data = dfaddcol(data, "P1", prices[.,1]);
data = dfaddcol(data, "P2", prices[.,2]);
data = dfaddcol(data, "P3", prices[.,3]);
data = dfaddcol(data, "P4", prices[.,4]);
data = dfaddcol(data, "P5", prices[.,5]);
data = dfaddcol(data, "TOTEXP", totexp);
data = dfaddcol(data, "Z1", instr);
data = dfaddcol(data, "X1", intcpt);

qOutFull = quaidsFull(data, shareVars, priceVars, "TOTEXP", "Z1", "X1", aCtl);
call assert_true(maxc(maxc(abs(qOutFull.bestB - qOut.bestB))) == 0,
    "quaidsFull does not match quaidsFit under library quaids; alone");


/* --- Elasticities, shares, Slutzky, welfare --- */

n = qOut.n;
nint = qOut.nint;
m_ = meanc(qOut.intcptFull~prices~totexp);
intcptPt = m_[1:1+nint];
pricesPt = m_[1+nint+1:1+nint+n];
totexpPt = m_[1+nint+n+1];

elasOut = quaidsElasFit(qOut.bestB, qOut.bestV, intcptPt, pricesPt, totexpPt, aCtl);
call assert_true(rows(elasOut.er) == N, "quaidsElasFit shape invalid");
call printQuaidsElas(elasOut);

{ erDeprecated, epDeprecated, epcDeprecated } = quaidsElas_(qOut.bestB, intcptPt, pricesPt, totexpPt, aCtl);
call assert_true(maxc(maxc(abs(erDeprecated - elasOut.er))) == 0, "quaidsElas_ does not match quaidsElasFit");

sharesOut = quaidsSharesFit(qOut.bestB, qOut.bestV, intcptPt, pricesPt, totexpPt, aCtl);
call assert_true(abs(sumc(sharesOut.w) - 1) < 1e-8, "quaidsSharesFit adding-up failed");
call printQuaidsShares(sharesOut);

call quaidsSlutzky(qOut.bestB, qOut.intcptFull, prices, totexp, aCtl);

wOut = quaidsWelfareFit(qOut.bestB, qOut.bestV, intcptPt, pricesPt, pricesPt, totexpPt, aCtl);
call assert_true(wOut.cv == 0 and wOut.ev == 0, "quaidsWelfareFit zero-price-change identity failed");
call printQuaidsWelfare(wOut);


/* --- Hypothesis tests (need an unconstrained fit) --- */

aCtlUnc = quaidsControlCreate();
aCtlUnc.linear = 0;
aCtlUnc.maxiter = 100;
aCtlUnc = quaidsSetHomogeneity(aCtlUnc, 0);
aCtlUnc.err = .001;
qOutUnc = quaidsFit(w, intcpt, prices, totexp, instr, aCtlUnc);

{ statH, pvalH, dfH } = quaidsHomogeneityTest(qOutUnc);
call assert_true(dfH == N-1, "quaidsHomogeneityTest df invalid");
{ statJ, pvalJ, dfJ } = quaidsJointTest(qOutUnc);
call assert_true(dfJ > dfH, "quaidsJointTest df invalid");
{ statQ, pvalQ, dfQ } = quaidsQuadraticTest(qOutUnc);
call assert_true(dfQ == N-1, "quaidsQuadraticTest df invalid");


/* --- Zero-share correction, robust SE, replicate weights, workflow --- */

zOut = quaidsZeroFit(w, intcpt, prices, totexp, instr, aCtl);
call assert_true(zOut.converged == 1, "quaidsZeroFit did not converge");
call printQuaidsZero(zOut);

rOut = quaidsRobustFit(qOut, w, prices, totexp, aCtl);
call assert_true(rows(rOut.se) > 0, "quaidsRobustFit shape invalid");
call printQuaidsRobust(rOut);

nRep = 5;
repWeights = ones(tobs, nRep);
i = 1;
do while i <= nRep;
    repWeights[((i-1)*(tobs/nRep)+1):(i*(tobs/nRep)), i] = 0;
    i = i + 1;
endo;
repOut = quaidsReplicateWeightFit(w, intcpt, prices, totexp, instr, aCtl, repWeights, (nRep-1)/nRep);
call assert_true(repOut.nCompleted >= 1, "quaidsReplicateWeightFit: no replicates completed");
call printQuaidsReplicateWeight(repOut);

wfOut = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl);
call assert_true(wfOut.converged == 1, "quaidsWorkflowFit did not converge");

pricesPt1 = wfOut.evalPrices;
pricesPt1[1] = pricesPt1[1] + ln(1.05);
wfScenario = quaidsWorkflowScenarioFit(w, intcpt, prices, totexp, instr, aCtl,
    wfOut.evalIntcpt, wfOut.evalPrices, pricesPt1, wfOut.evalTotexp);
call assert_true(wfScenario.welfareValid == 1, "quaidsWorkflowScenarioFit welfare block invalid");

sampwt = ones(tobs, 1);
wfSurvey = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, sampwt);
call assert_true(wfSurvey.converged == 1, "quaidsSurveyWorkflowFit did not converge");

/* --- PR-202 solution-stability diagnostic (src/quaidsstability.src) ---
   Both procedures through `library quaids;` alone: the private LM probe
   lives inside the package, so no optmt/sslib/pubtable is needed. Only the
   result contract is asserted here; the classification itself is covered
   by tests/quaids_stability_test.e. */

stCheap = quaidsStabilityDiagnostics(qOut);
call assert_true(stCheap.applicable == 1 and stCheap.status >= 0 and stCheap.status <= 6
    and stCheap.status /= 4 and stCheap.status /= 5
    and stCheap.statusLabel $/= "" and stCheap.outsideEvidence == 0,
    "quaidsStabilityDiagnostics result contract invalid");

stMulti = quaidsStabilityMultiStart(w, intcpt, prices, totexp, instr, aCtl);
call assert_true(stMulti.applicable == 1 and stMulti.status >= 0 and stMulti.status <= 8
    and stMulti.status /= 7 and stMulti.statusLabel $/= ""
    and (stMulti.startStable == 0 or stMulti.startStable == 1)
    and rows(stMulti.armConverged) == 8 and stMulti.critTol == .12 and stMulti.coefTol == .05
    and stMulti.shareTol == .001 and stMulti.minValid == 2,
    "quaidsStabilityMultiStart result contract invalid");
call assert_true(stMulti.armConverged[1] == qOut.converged and stMulti.armIterations[1] == qOut.iterations,
    "quaidsStabilityMultiStart arm 1 is not the caller's own fit");
/* 0.6.0 (PR-202 D4): additive workflow stability echo through the
   installed package -- the three new quaidsWorkflowOut fields exist, equal
   the cheap tier on the core fit, and stabilityEstablished is always 0. */
call assert_true(wfOut.stabilityStatus == stCheap.status and wfOut.stabilityLabel $== stCheap.statusLabel
    and wfOut.stabilityEstablished == 0 and wfOut.postValid == (wfOut.converged == 1),
    "quaidsWorkflowFit stability echo does not match quaidsStabilityDiagnostics");
call assert_true(wfScenario.stabilityStatus == wfOut.stabilityStatus and wfScenario.stabilityEstablished == 0,
    "quaidsWorkflowScenarioFit stability echo invalid");
call assert_true(wfSurvey.stabilityStatus >= 0 and wfSurvey.stabilityStatus <= 7 and wfSurvey.stabilityLabel $/= ""
    and wfSurvey.stabilityEstablished == 0,
    "quaidsSurveyWorkflowFit stability echo invalid");
print "quaidsStabilityMultiStart status " $+ ftocv(stMulti.status, 1, 0) $+ " " $+ stMulti.statusLabel;

struct quaidsControl aCtlLA;
aCtlLA = aCtl;
aCtlLA.maxiter = 1;
stLA = quaidsStabilityMultiStart(w, intcpt, prices, totexp, instr, aCtlLA);
call assert_true(stLA.status == 7 and stLA.statusLabel $== "NOT-ITERATED" and stLA.startStable == 0,
    "quaidsStabilityMultiStart LA-AIDS is not NOT-ITERATED");

/* --- 0.7.0 (roadmap D-C4.5): distributional scenario engine
   (src/quaidsscenario.src) through the installed package. Its five
   structs are defined in quaidsscenario.src, not quaids.sdf (design risk
   R6: struct availability under library lazy loading). A contract check
   only: the numbers are validated by tests/quaids_scenario*_test.e and
   tests/quaids_incidence_test.e. The 5-good DGP above has shares outside
   [0, 1], which would flag every household, so this block uses its own
   small LA-AIDS sample (4 goods, one shifter, valid shares). */
struct quaidsControl aCtlSc;
aCtlSc = quaidsControlCreate();
aCtlSc.linear = 1;
aCtlSc.maxiter = 1;                   // LA-AIDS, alpha0 = 0
rndseed 4501;
tS = 600;
zS = rndn(tS, 1);
pS = .05*rndn(tS, 4);
xS = 7 + .5*rndn(tS, 1);
ivS = xS + .2*rndn(tS, 1);
gS = { .08 -.03 -.03 -.02, -.03 .06 -.01 -.02, -.03 -.01 .07 -.03, -.02 -.02 -.03 .07 };
bS = -.06~.015~.025~.02;
eS = .02*rndn(tS, 3);
eS = eS~(-sumr(eS));
wS = (.65~.175~.125~.05) + zS*(.02~(-.01)~(-.005)~(-.005)) + pS*gS + xS.*bS + eS;
wS = wS - (pS*meanc(wS)).*bS;                  // one-pass Stone-index deflator
wtS = .5 + rndu(tS, 1);
qLA = quaidsFit(wS, zS, pS, xS, ivS, aCtlSc);
scP = quaidsScenarioPrice("Good 1 +5%", ln(1.05)~zeros(1, 3));
scA = quaidsScenarioAdValorem("VAT 10% on good 1", zeros(1, 4), 0.1~zeros(1, 3), rho=1);
scS = quaidsScenarioSpecific("Unit tax on good 2", zeros(1, 4), 0~0.01~0~0);
scN = quaidsScenarioNewPrices("New prices", pS + 0.01);
call assert_true(maxc(maxc(abs(quaidsScenarioApply(scA, pS) - quaidsScenarioApply(quaidsScenarioPrice("p", ln(1.1)~zeros(1, 3)), pS)))) < 1e-14,
    "quaidsScenarioAdValorem with rho = 1 differs from the price scenario");
call assert_true(rows(quaidsScenarioApply(scS, pS)) == tS and rows(quaidsScenarioApply(scN, pS)) == tS,
    "quaidsScenarioApply shape invalid");
hw = quaidsHouseholdWelfareFit(qLA.bestB, zS, pS, scA, xS, aCtlSc);
call assert_true(hw.nobs == tS and hw.nInvalid == 0 and sumc(hw.valid) == tS and hw.model $== "LA-AIDS" and hw.stoneAlpha0 == 0
    and minc(hw.cv) > 0 and minc(hw.revenue) > 0 and rows(hw.P1) == tS,
    "quaidsHouseholdWelfareFit result contract invalid");
grp = quaidsWeightedQuantileGroups(xS, wtS, 5);
des = quaidsSurveyDesignCreate(wtS);
des.strata = 1 + (seqa(1, 1, tS) .> tS/2);
des.psu = ceil(seqa(1, 1, tS)/20);
des.fpc = .1 + 0*wtS;
inc = quaidsWelfareIncidence(hw, des, grp);
incF = quaidsWelfareIncidenceFit(qLA.bestB, qLA.bestV, zS, pS, scA, xS, aCtlSc, des, grp);
call assert_true(rows(inc.cv) == 6 and cols(inc.cv) == 5 and inc.nGroups == 5 and inc.seParamSource $== "none"
    and incF.seParamSource $== "bestV" and inc.designStrata == 1 and inc.designPSU == 1 and inc.designFPC == 1
    and inc.nPSU == tS/20 and incF.cv == inc.cv and incF.cvSeDesign == inc.cvSeDesign and abs(inc.cv[6, 5] - 1) < 1e-12
    and minc(minc(incF.cvSeParam[., 1:4])) > 0 and minc(minc(inc.cvSeDesign[., 1:4])) > 0,
    "quaidsWelfareIncidence/quaidsWelfareIncidenceFit result contract invalid");
call printQuaidsIncidence(incF);
scOut = quaidsScenarioWorkflowFit(wS, zS, pS, xS, ivS, aCtlSc, scP, des, grp);
call assert_true(scOut.postValid == 1 and scOut.tier $== "Stable" and scOut.hw.nobs == tS and scOut.hw.nInvalid == 0
    and scOut.inc.seParamSource $== "bestV" and scOut.robustValid == 1 and scOut.incRobust.seParamSource $== "robust",
    "quaidsScenarioWorkflowFit result contract invalid");
call printQuaidsScenarioWorkflow(scOut);
/* 0.7.0 (D-C2.5): exogenous-expenditure mode, the expenditure-endogeneity
   test and weak-IV reporting through the installed package. LA-AIDS
   (aCtlLA.maxiter = 1) keeps it fast and free of convergence questions. */
struct quaidsControl aCtlEx;
call assert_true(quaidsGetExpenditureMode(aCtlLA) $== "iv", "quaidsGetExpenditureMode default is not iv");
aCtlEx = quaidsSetExpenditureMode(aCtlLA, "exogenous");
call assert_true(aCtlEx.exogenous == 1 and quaidsGetExpenditureMode(aCtlEx) $== "exogenous",
    "quaidsSetExpenditureMode(exogenous) did not take effect");
qIVd = quaidsFit(w, intcpt, prices, totexp, instr, aCtlLA);
{ exStat, exPval, exDf } = quaidsExogeneityTest(qIVd);
call assert_true(qIVd.nu == 1 and qIVd.exogenous == 0 and exDf == qIVd.n-1 and exStat >= 0 and exPval >= 0 and exPval <= 1,
    "quaidsExogeneityTest on an IV fit invalid");
qExd = quaidsFit(w, intcpt, prices, totexp, instr, aCtlEx);
call assert_true(qExd.nu == 0 and qExd.exogenous == 1 and rows(qExd.bestB) == rows(qIVd.bestB)-1,
    "exogenous-mode quaidsFit shape invalid");
call assert_true(qExd.endogTestValid == 1 and qExd.endogTestStat == exStat and qExd.endogTestPval == exPval,
    "exogenous-mode endogTestStat does not equal the IV fit's quaidsExogeneityTest (LA-AIDS)");
qExd0 = quaidsFit(w, intcpt, prices, totexp, 0, aCtlEx);
call assert_true(qExd0.ninst == 0 and qExd0.endogTestValid == 0 and qExd0.endogTestReason $== "no instruments",
    "exogenous-mode quaidsFit with instr = 0 invalid");
ivOutd = quaidsWeakIVFit(intcpt, prices, totexp, instr);
call assert_true(ivOutd.ninst == cols(instr) and ivOutd.partialF > 0 and ivOutd.robustType $== "HC1"
    and abs(ivOutd.partialF - qExd.ivPartialF) < 1e-8*abs(ivOutd.partialF),
    "quaidsWeakIVFit invalid or inconsistent with qOut.ivPartialF");
call printQuaidsWeakIV(ivOutd);
eOutd = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aCtlLA);
call assert_true(eOutd.mode $== "iv" and eOutd.testValid == 1 and eOutd.stat == exStat and eOutd.robustValid == 0
    and eOutd.weakPartialF == ivOutd.partialF,
    "quaidsEndogeneityFit invalid or inconsistent");
call printQuaidsEndogeneity(eOutd);
wfOutd = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtlLA);
call assert_true(wfOutd.expenditureMode $== "iv" and wfOutd.endogTestValid == 1 and wfOutd.endogTestStat == exStat
    and wfOutd.ivPartialF == ivOutd.partialF and scalmiss(wfOutd.endogRobustStat),
    "quaidsWorkflowFit endogeneity/weak-IV fields invalid");

/* Stage C of the fresh-user audit (additive API): the new procedures
   resolve and agree with the procedures they wrap, through the installed
   package. */
{ ipS, ppS, tpS } = quaidsEvalPoint(qIVd, prices, totexp);
call assert_true(ipS[1] == 1 and maxc(abs(ipS - wfOutd.evalIntcpt)) == 0 and maxc(abs(ppS - wfOutd.evalPrices)) == 0
    and tpS == wfOutd.evalTotexp, "quaidsEvalPoint does not equal the workflow evaluation point");
qNm = quaidsSetNames(qIVd, quaidsNameVector(0$+"G"$+ftocv(seqa(1, 1, qIVd.n), 1, 0)));
call assert_true(qNm.wnam[2] $== "G2" and maxc(maxc(abs(qNm.bestB - qIVd.bestB))) == 0, "quaidsSetNames/quaidsNameVector invalid");
/* aCtlLA keeps aCtl.linear = 0: a one-step Stone QUAIDS, tier Experimental */
call assert_true(qIVd.model $== "Stone QUAIDS" and quaidsTier(qIVd) $== "Experimental" and quaidsWorkflowTier(wfOutd) $== "Experimental", "quaidsTier/quaidsWorkflowTier invalid");
qAe = quaidsAddEndogTest(qIVd);
call assert_true(qAe.endogTestValid == 1 and qAe.endogTestStat == exStat, "quaidsAddEndogTest does not equal quaidsExogeneityTest");
rfS = quaidsRobustFullFit(qIVd, w, prices, totexp, aCtlLA);
call assert_true(maxc(maxc(abs(rfS.bestV - wfOutd.robustBestV))) == 0, "quaidsRobustFullFit does not equal the workflow robust covariance");
sS = quaidsSlutzkyFit(qIVd.bestB, qIVd.bestV, ipS, ppS, tpS, aCtlLA);
elS = quaidsElasFit(qIVd.bestB, qIVd.bestV, ipS, ppS, tpS, aCtlLA);
call assert_true(maxc(maxc(abs(sS.s - sS.shares.*elS.epc))) < 1e-10*maxc(1|maxc(maxc(abs(sS.s)))), "quaidsSlutzkyFit is not diag(w)*epc");
call printQuaidsSlutzky(sS);
ssS = quaidsSlutzkySampleFit(qIVd.bestB, qIVd.intcptFull, prices, totexp, aCtlLA);
call assert_true(ssS.nobs == rows(prices) and ssS.nViolate == sumc(ssS.violates), "quaidsSlutzkySampleFit invalid");
printQuaidsWorkflow(wfOutd, seType="robust");
dfS = asDF(w[., 1], "s1");
jS = 2;
do while jS <= cols(w);
    dfS = dfaddcol(dfS, "s" $+ ftos(jS, "%*.*lf", 1, 0), w[., jS]);
    jS = jS + 1;
endo;
jS = 1;
do while jS <= cols(prices);
    dfS = dfaddcol(dfS, "p" $+ ftos(jS, "%*.*lf", 1, 0), prices[., jS]);
    jS = jS + 1;
endo;
dfS = dfaddcol(dfS, "lnx", totexp);
dfS = dfaddcol(dfS, "z1", instr[., 1]);
svS = (0 $+ "s" $+ ftocv(seqa(1, 1, cols(w)), 1, 0)) $| "";
svS = svS[1:cols(w)];
pvS = (0 $+ "p" $+ ftocv(seqa(1, 1, cols(prices)), 1, 0)) $| "";
pvS = pvS[1:cols(prices)];
fdS = quaidsFullData(dfS, svS, 0, pvS, "lnx", "z1");
qFS = quaidsFullFit(dfS, svS, 0, pvS, "lnx", "z1", aCtlLA);
call assert_true(fdS.nobs == rows(w) and qFS.wnam[1] $== "s1", "quaidsFullData/quaidsFullFit invalid");

/* Stage E (0.8.0): the new names under library quaids */
aCtlE = quaidsSetModel(quaidsControlCreate(), "la-aids");
call assert_true(aCtlE.linear == 1 and aCtlE.maxiter == 1, "quaidsSetModel(la-aids) invalid");
aCtlE0 = quaidsSetRestrictions(aCtlE, "none");
call assert_true(aCtlE0.homogenous == 0 and quaidsGetRestrictions(aCtlE0) $== "none", "quaidsSetRestrictions/quaidsGetRestrictions invalid");
wfE = quaidsWorkflowWelfareFit(w, intcpt, prices, totexp, instr, aCtl, wfOut.evalIntcpt, wfOut.evalPrices, pricesPt1, wfOut.evalTotexp);
call assert_true(wfE.cv == wfScenario.cv, "quaidsWorkflowWelfareFit does not equal quaidsWorkflowScenarioFit");


print "";
print "package_public_api_core_only.e: ALL CHECKS PASSED (optmt never loaded)";
