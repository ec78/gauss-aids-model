/*
** b2_crn.template.e -- one INV-F I2 member (kind 3) for hyp 1,
** slot 1, replicate r. Common random numbers with its I1 member: the same
** state/observation streams, only the simulation initial state changes to
** treatment I2, a draw from N(a1, P1) of the saved frozen smoother call
** (init_draw stream 71115010).
**   hyp 1: (a1, P1) from the global outer job (all-floor Q); y regenerated
**          from N0 with the outer streams; all-floor evaluations and the
**          unrestricted arm (I1 member: the global outer replicate).
**   hyp 2: (theta_hat, a1, P1) from the gamma outer job; y* regenerated
**          from theta_hat with the boot streams; gamma-null and
**          unrestricted arms (I1 member: the gamma warp draw).
** Rows: B2_DESIGN, B2_DRAW (tag iseed ok evmin evmax evrank d'), B2_SIM, B2_EVAL (hyp 1), B2_FITSTART/B2_FIT/B2_Q.
*/
new;
library cmlmt, tsmt, sslib;
#include b2_includes.inc
dataSeed = 1001;
#include b2_cell.inc
cell = 1;
slot = 1;
rr = 10;
hyp = 1;
sseed = 71111010;
oseed = 71112010;
iseed = 71115010;
capIters = 500;
capTime = 2;
work = "C:/Users/Owner/orca/workspaces/gauss-aids-model/tvp-boundary-inference-b0/dev/experiments/tvp_boundary_inference_b2/results/work";
#include b2_head.inc

tgo = cell~slot~hyp~rr~1;
tg = cell~slot~hyp~rr~3;
f = _b2WorkName(work, "a1", tgo);
load a1 = ^f;
f = _b2WorkName(work, "p1", tgo);
load P1 = ^f;
if hyp == 1;
    qn = qN0;
else;
    f = _b2WorkName(work, "nq", tgo);
    load qn = ^f;
endif;
{ d, okd, evi } = _b2I2Draw(a1, P1, iseed);
print "B2_DRAW" tg iseed okd evi d';
if okd;
    { ysim, ssim } = _b2Simulate(Zarr, d, qn, H, sseed, oseed);
    f = _b2WorkName(work, "y", tg);
    save ^f = ysim;
    print "B2_SIM" tg sseed oseed sumc(sumc(ysim)) sumc(sumc(abs(ysim))) sumc(sumc(ssim));
    if hyp == 1;
        print "B2_EVAL" tg -12 _convLL(Zarr, fl12*ones(k_states, 1), H, ysim, n1);
        print "B2_EVAL" tg -10 _convLL(Zarr, fl10*ones(k_states, 1), H, ysim, n1);
    else;
        { bi0, bll0, bq0 } = _b2ArmFit(Zarr, H, ysim, n1, fmG, fl12*fmG, qsc, qmults, tg, 1, capIters, capTime);
    endif;
    { biU, bllU, bqU } = _b2ArmFit(Zarr, H, ysim, n1, zeros(k_states, 1), zeros(k_states, 1), qsc, qmults, tg, 2, capIters, capTime);
endif;
print "B2_JOB_DONE";
