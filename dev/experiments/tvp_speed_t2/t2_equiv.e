/*
** t2_equiv.e -- harness-equivalence gate (protocol section 2; part of P0).
** Arm SHIP of t2_lib.src's _t2Chain() (arm 0) must reproduce the shipped
** path EXACTLY (difference == 0) on two datasets:
**   1. the Stage 6 fixture: n1 = 2, tobs 120, seed 7, Phase C draft truth
**      Q (qscale 1), H = 2.5e-5*eye(2), shipped q0;
**   2. one calibration cell: n1 = 2, tobs 200, seed equivCalSeed (7901,
**      the first T2 calibration seed), oracle H, qscale 0.01, shipped q0.
** Caps are the study's DGP caps (500 iterations, 600 minutes). Checked,
** per dataset:
**   - public quaidsTVPFit()'s Qfit, bFinal and mleRetcode equal arm
**     SHIP's;
**   - a direct _quaidsTVPMLEFit() call's sOut.mleResults.NumIterations
**     (and its final_params and retcode) equal arm SHIP's (quaidsTVPOut
**     does not expose iterations; as quaidstvpfit_test.e does for rc).
** Arm BFGS is run on the fixture and only reported.
**
** run_t2.ps1 runs this file as is. Smoke mode (run_t2.ps1 -Smoke) runs a
** generated copy in which equivCalSeed is replaced by a non-study seed.
*/
new;
library cmlmt, tsmt, sslib;
#include t2_includes.inc

equivCalSeed = 7901;

proc (1) = _t2EquivOne(label, tobs, seed, qscale);
    local n1, w, prices, totexp, H, trueQ, q0, capIters, capTime, Zarr, y, qS, rcS, itS, fctS, gS, bS, cS, mS, chS, uS, okFit, okDirect;
    struct quaidsTVPControl tvpCtl;
    struct quaidsTVPOut tvOut;
    struct ssOut sD;
    n1 = 2;
    capIters = 500;
    capTime = 600;
    { w, prices, totexp, H, trueQ } = _t2Data(1, n1, tobs, seed, 1, qscale);
    q0 = _t2QShipped(H, n1);
    Zarr = _s0Zarr(w, prices, totexp);
    y = w[., 1:n1];

    tvpCtl = quaidsTVPControlCreate();
    tvpCtl.maxIters = capIters;
    tvpCtl.maxTime = capTime;
    screen off;
    tvOut = quaidsTVPFit(w, prices, totexp, H, q0, tvpCtl);
    sD = _quaidsTVPMLEFit(Zarr, H, y, q0, n1, capIters, capTime);
    { qS, rcS, itS, fctS, gS, bS, cS, mS, chS, uS } = _t2Chain(w, prices, totexp, H, q0, capIters, capTime, 0);
    screen on;

    okFit = maxc(abs(tvOut.Qfit - qS)) == 0 and maxc(maxc(abs(tvOut.bFinal - bS))) == 0 and tvOut.mleRetcode == rcS;
    okDirect = sD.mleResults.NumIterations == itS and maxc(abs(sD.final_params - qS)) == 0 and sD.mleResults.retcode == rcS;
    print "T2_EQ_" $+ label $+ "_QFIT_MAXDIFF" maxc(abs(tvOut.Qfit - qS));
    print "T2_EQ_" $+ label $+ "_BFINAL_MAXDIFF" maxc(maxc(abs(tvOut.bFinal - bS)));
    print "T2_EQ_" $+ label $+ "_RC" tvOut.mleRetcode rcS sD.mleResults.retcode;
    print "T2_EQ_" $+ label $+ "_ITERS" sD.mleResults.NumIterations itS;
    print "T2_EQ_" $+ label $+ "_DIRECT_QFIT_MAXDIFF" maxc(abs(sD.final_params - qS));
    print "T2_EQ_" $+ label $+ "_LL" _convLL(Zarr, qS, H, y, n1);
    print "T2_EQ_" $+ label $+ "_PASS" (okFit and okDirect);
    retp(okFit and okDirect);
endp;

format /re 24,16;
okFix = _t2EquivOne("FIXTURE", 120, 7, 1);
okCal = _t2EquivOne("CAL", 200, equivCalSeed, 0.01);
print "T2_EQ_CAL_SEED" equivCalSeed;

/* Arm BFGS on the fixture: reported only. */
{ w, prices, totexp, H, trueQ } = _t2Data(1, 2, 120, 7, 1, 1);
q0 = _t2QShipped(H, 2);
Zarr = _s0Zarr(w, prices, totexp);
screen off;
{ qS, rcS, itS, fctS, gS, bS, cS, mS, chS, uS } = _t2Chain(w, prices, totexp, H, q0, 500, 600, 0);
{ qB, rcB, itB, fctB, gB, bB, cB, mB, chB, uB } = _t2Chain(w, prices, totexp, H, q0, 500, 600, 1);
screen on;
print "T2_EQ_BFGS_RC" rcB;
print "T2_EQ_BFGS_ITERS" itB;
print "T2_EQ_BFGS_NOBJ_SHIP_BFGS" uS uB;
print "T2_EQ_BFGS_DLL" _convLL(Zarr, qB, H, w[., 1:2], 2) - _convLL(Zarr, qS, H, w[., 1:2], 2);
print "T2_EQ_BFGS_QFIT_MAXDIFF" maxc(abs(qB - qS));
print "T2_EQ_PASS" (okFix and okCal);
print "T2_EQ_DONE";
