/*
** b3_moracle.template.e -- one cell-E GAMMA-null oracle warp draw (hyp 2,
** kind 3), the B3 negative control. Derived from b3_mwarp.template.e (the
** byte-copy of B2's b2_mwarp.template.e); the ONLY change is where the
** simulation nuisance and initial state come from:
**   0 = 1 (study): Q = the TRUE Ngamma Q (qNg: alpha 1e-7, gamma
**          exactly 0, beta 1e-6) and initial state aStar, i.e. exactly
**          the outer DGP, but with the unit's boot_state/boot_obs streams
**          (the same streams as its mwarp draw: common random numbers).
**          Needs no input from the outer job.
**   0 = 0 (G-EQ "theta_hat mode", S0 only): Q = the outer job's
**          saved theta_hat and initial state its saved a1 (I1), exactly as
**          mwarp; the rows must then equal the mwarp rows bitwise.
** Simulates the oracle y with the boot streams, saves it and fits the gamma-null arm
** (arm 1) and the unrestricted arm (arm 2) with the frozen B2 arm code.
** Rows: B2_DESIGN, B2_SIM, B2_FITSTART/B2_FIT/B2_Q (B2 row tags kept so the
** frozen extraction and analyzer rules apply unchanged).
*/
new;
library cmlmt, tsmt, sslib;
#include b3_includes.inc
dataSeed = 1001;
#include b3_cell.inc
cell = 1;
slot = 1;
rr = 5;
sseed = 71123005;
oseed = 71124005;
omode = 0;
capIters = 500;
capTime = 2;
work = "C:/Users/Owner/orca/workspaces/gauss-aids-model/tvp-boundary-inference-b0/dev/experiments/tvp_boundary_inference_b3_v31/results/work/geq";
#include b3_head.inc

tgo = cell~slot~2~rr~1;
tg = cell~slot~2~rr~3;
if omode == 1;
    qn = qNg;
    a1 = aStar;
else;
    f = _b2WorkName(work, "nq", tgo);
    load qn = ^f;
    f = _b2WorkName(work, "a1", tgo);
    load a1 = ^f;
endif;
{ ysim, ssim } = _b2Simulate(Zarr, a1, qn, H, sseed, oseed);
f = _b2WorkName(work, "y", tg);
save ^f = ysim;
print "B2_SIM" tg sseed oseed sumc(sumc(ysim)) sumc(sumc(abs(ysim))) sumc(sumc(ssim));
{ bi0, bll0, bq0 } = _b2ArmFit(Zarr, H, ysim, n1, fmG, fl12*fmG, qsc, qmults, tg, 1, capIters, capTime);
{ biU, bllU, bqU } = _b2ArmFit(Zarr, H, ysim, n1, zeros(k_states, 1), zeros(k_states, 1), qsc, qmults, tg, 2, capIters, capTime);
print "B2_JOB_DONE";
