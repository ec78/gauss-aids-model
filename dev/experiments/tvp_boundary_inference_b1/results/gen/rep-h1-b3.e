/*
** b1_rep.template.e -- one B1 bootstrap replicate. Loads the observed
** job's period-1 smoothed state and null Q for hypothesis 1,
** simulates y with Z and H fixed from the seed-table pair (51003,
** 52003), saves it for the replay job, then refits: global null
** (hyp 1) by evaluation at the all-floor Q plus the unrestricted arm;
** gamma null (hyp 2) by the constrained arm plus the unrestricted arm.
** Same objective, starts, caps and validity rule as the observed job.
** See PROTOCOL.md.
**
** Tagged rows: B1_SIM hyp b sseed oseed sum(y) sum(|y|) sum(states);
** B1_EVAL hyp b -12 ll; B1_FITSTART/B1_FIT/B1_Q.
*/
new;
library cmlmt, tsmt, sslib;
#include b1_includes.inc
dataSeed = 1001;
#include b1_cell.inc

hyp = 1;
bb = 3;
sseed = 51003;
oseed = 52003;
capIters = 500;
capTime = 2;
work = "C:/Users/Owner/orca/workspaces/gauss-aids-model/tvp-boundary-inference-b0/dev/experiments/tvp_boundary_inference_b1/results/work";
format /re 24,16;

f = work $+ "/b1a1h" $+ ftos(hyp, "%*.*lf", 1, 0);
load a1 = ^f;
f = work $+ "/b1qnh" $+ ftos(hyp, "%*.*lf", 1, 0);
load qn = ^f;
{ ysim, ssim } = _b1Simulate(Zarr, a1, qn, H, sseed, oseed);
f = work $+ "/b1yh" $+ ftos(hyp, "%*.*lf", 1, 0) $+ "b" $+ ftos(bb, "%*.*lf", 1, 0);
save ^f = ysim;
print "B1_SIM" hyp bb sseed oseed sumc(sumc(ysim)) sumc(sumc(abs(ysim))) sumc(sumc(ssim));

if hyp == 1;
    print "B1_EVAL" 1 bb -12 _convLL(Zarr, qn, H, ysim, n1);
else;
    { bi0, bll0, bq0 } = _b1ArmFit(Zarr, H, ysim, n1, fmG, fl12*fmG, qsc, qmults, 2, bb, 1, capIters, capTime);
endif;
{ biU, bllU, bqU } = _b1ArmFit(Zarr, H, ysim, n1, zeros(k_states, 1), zeros(k_states, 1), qsc, qmults, hyp, bb, 2, capIters, capTime);
print "B1_REP_DONE";
