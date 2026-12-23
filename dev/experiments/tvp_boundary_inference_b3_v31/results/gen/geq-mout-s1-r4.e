/*
** b2_mout.template.e -- one cell-E GAMMA-null outer replicate (hyp 2,
** kind 1). Simulates y from Ngamma (alpha 1e-7, gamma exactly 0, beta
** 1e-6; initial state aStar) with the outer streams, saves it, fits the
** gamma-null arm (arm 1, gamma fixed at 1e-12 x qsc) and the unrestricted
** arm (arm 2); if 1 = 1 (r <= S1) also the reoptimized floor
** arm (arm 3, gamma fixed at 1e-10 x qsc). At the best valid gamma-null Q
** it runs the frozen smoother call and saves the null Q (theta_hat) and
** (a1, P1) for the warp job (I1) and the INV-F I2 member.
** Rows: B2_DESIGN, B2_SIM, B2_FITSTART/B2_FIT/B2_Q, B2_INIT, B2_NULLQ.
*/
new;
library cmlmt, tsmt, sslib;
#include b3_includes.inc
dataSeed = 1001;
#include b3_cell.inc
cell = 1;
slot = 1;
rr = 4;
sseed = 71121004;
oseed = 71122004;
floorReopt = 1;
capIters = 500;
capTime = 2;
work = "C:/Users/Owner/orca/workspaces/gauss-aids-model/tvp-boundary-inference-b0/dev/experiments/tvp_boundary_inference_b3_v31/results/work/geq";
#include b3_head.inc

tg = cell~slot~2~rr~1;
{ ysim, ssim } = _b2Simulate(Zarr, aStar, qNg, H, sseed, oseed);
f = _b2WorkName(work, "y", tg);
save ^f = ysim;
print "B2_SIM" tg sseed oseed sumc(sumc(ysim)) sumc(sumc(abs(ysim))) sumc(sumc(ssim));
{ bi0, bll0, bq0 } = _b2ArmFit(Zarr, H, ysim, n1, fmG, fl12*fmG, qsc, qmults, tg, 1, capIters, capTime);
{ biU, bllU, bqU } = _b2ArmFit(Zarr, H, ysim, n1, zeros(k_states, 1), zeros(k_states, 1), qsc, qmults, tg, 2, capIters, capTime);
if floorReopt;
    { biF, bllF, bqF } = _b2ArmFit(Zarr, H, ysim, n1, fmG, fl10*fmG, qsc, qmults, tg, 3, capIters, capTime);
endif;
if bi0 > 0;
    { a1, P1, aTs, aTf, lls } = _b2SmoothState1(Zarr, bq0, H, ysim, n1);
    print "B2_INIT" tg bi0 lls maxc(abs(aTs - aTf)) a1';
    print "B2_NULLQ" tg bq0';
    f = _b2WorkName(work, "nq", tg);
    save ^f = bq0;
    f = _b2WorkName(work, "a1", tg);
    save ^f = a1;
    f = _b2WorkName(work, "p1", tg);
    save ^f = P1;
endif;
print "B2_JOB_DONE";
