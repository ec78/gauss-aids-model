/*
** b2_gout.template.e -- one cell-E GLOBAL-null outer replicate (hyp 1,
** kind 1). Simulates y from N0 (every Q element exactly 0, initial state
** aStar) with the outer_state/outer_obs streams, saves it for replay,
** evaluates the all-floor null LL at 1e-12 and 1e-10 x qsc, and fits the
** unrestricted arm (3 starts). If 0 = 1 (slot 1, r <= NCRN), also
** runs the frozen smoother call at the all-floor Q and saves (a1, P1) for
** the INV-F I2 member. See PROTOCOL.md.
** Rows: B2_DESIGN, B2_SIM, B2_EVAL, B2_FITSTART/B2_FIT/B2_Q, B2_INIT.
*/
new;
library cmlmt, tsmt, sslib;
#include b2_includes.inc
dataSeed = 1002;
#include b2_cell.inc
cell = 1;
slot = 2;
rr = 100;
sseed = 71211100;
oseed = 71212100;
crn = 0;
capIters = 500;
capTime = 2;
work = "C:/Users/Owner/orca/workspaces/gauss-aids-model/tvp-boundary-inference-b0/dev/experiments/tvp_boundary_inference_b2/results/work";
#include b2_head.inc

tg = cell~slot~1~rr~1;
{ ysim, ssim } = _b2Simulate(Zarr, aStar, qN0, H, sseed, oseed);
f = _b2WorkName(work, "y", tg);
save ^f = ysim;
print "B2_SIM" tg sseed oseed sumc(sumc(ysim)) sumc(sumc(abs(ysim))) sumc(sumc(ssim));
print "B2_EVAL" tg -12 _convLL(Zarr, fl12*ones(k_states, 1), H, ysim, n1);
print "B2_EVAL" tg -10 _convLL(Zarr, fl10*ones(k_states, 1), H, ysim, n1);
{ biU, bllU, bqU } = _b2ArmFit(Zarr, H, ysim, n1, zeros(k_states, 1), zeros(k_states, 1), qsc, qmults, tg, 2, capIters, capTime);
if crn;
    { a1, P1, aTs, aTf, lls } = _b2SmoothState1(Zarr, fl12*ones(k_states, 1), H, ysim, n1);
    print "B2_INIT" tg 0 lls maxc(abs(aTs - aTf)) a1';
    f = _b2WorkName(work, "a1", tg);
    save ^f = a1;
    f = _b2WorkName(work, "p1", tg);
    save ^f = P1;
endif;
print "B2_JOB_DONE";
