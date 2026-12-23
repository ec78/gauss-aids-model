/*
** b2_mwarp.template.e -- one cell-E GAMMA-null warp-speed draw (hyp 2,
** kind 2). Loads the outer replicate's best gamma-null Q (theta_hat, gamma
** at the 1e-12 floor) and its period-1 smoothed state a1 (treatment I1),
** simulates y* with the boot_state/boot_obs streams, saves it and fits
** the gamma-null arm (arm 1) and the unrestricted arm (arm 2). The driver
** runs this job only if the outer job saved theta_hat.
** Rows: B2_DESIGN, B2_SIM, B2_FITSTART/B2_FIT/B2_Q.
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
capIters = 500;
capTime = 2;
work = "C:/Users/Owner/orca/workspaces/gauss-aids-model/tvp-boundary-inference-b0/dev/experiments/tvp_boundary_inference_b3_v31/results/work/geq";
#include b3_head.inc

tgo = cell~slot~2~rr~1;
tg = cell~slot~2~rr~2;
f = _b2WorkName(work, "nq", tgo);
load qn = ^f;
f = _b2WorkName(work, "a1", tgo);
load a1 = ^f;
{ ysim, ssim } = _b2Simulate(Zarr, a1, qn, H, sseed, oseed);
f = _b2WorkName(work, "y", tg);
save ^f = ysim;
print "B2_SIM" tg sseed oseed sumc(sumc(ysim)) sumc(sumc(abs(ysim))) sumc(sumc(ssim));
{ bi0, bll0, bq0 } = _b2ArmFit(Zarr, H, ysim, n1, fmG, fl12*fmG, qsc, qmults, tg, 1, capIters, capTime);
{ biU, bllU, bqU } = _b2ArmFit(Zarr, H, ysim, n1, zeros(k_states, 1), zeros(k_states, 1), qsc, qmults, tg, 2, capIters, capTime);
print "B2_JOB_DONE";
