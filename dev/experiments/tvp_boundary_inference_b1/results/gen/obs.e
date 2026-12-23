/*
** b1_obs.template.e -- B1 observed-data job (one per study). Global
** null: likelihood evaluation at the all-floor Q (1e-12 and 1e-10 x
** qsc). Gamma null: constrained arm, three starts. Unrestricted arm,
** three starts (shared by both hypotheses). Floor-sensitivity
** evaluations, then the frozen smoother call at each hypothesis's best
** valid null Q; the period-1 smoothed state and null Q are saved for the
** replicate jobs. run_b1.ps1 substitutes 500, 2 and
** C:/Users/Owner/orca/workspaces/gauss-aids-model/tvp-boundary-inference-b0/dev/experiments/tvp_boundary_inference_b1/results/work. See PROTOCOL.md.
**
** Tagged rows (hyp: 0 shared unrestricted, 1 global, 2 gamma; b = 0):
**   B1_FITSTART/B1_FIT/B1_Q   see b1_lib.src _b1ArmFit
**   B1_EVAL   hyp b floorExp ll
**   B1_FLOOR  hyp ll12 ll10 bestNullIdx
**   B1_INIT   hyp bestNullIdx llSmooth rtsEndDiff a1_1..a1_k
**   B1_NULLQ  hyp q_1..q_k
*/
new;
library cmlmt, tsmt, sslib;
#include b1_includes.inc
dataSeed = 1001;
#include b1_cell.inc

capIters = 500;
capTime = 2;
work = "C:/Users/Owner/orca/workspaces/gauss-aids-model/tvp-boundary-inference-b0/dev/experiments/tvp_boundary_inference_b1/results/work";
format /re 24,16;
print "B1_CONFIG" n1Cell tobs seed harm qscale qsc fl12 fl10 capIters capTime;

/* global null: no free element, evaluation only */
qn1 = fl12*ones(k_states, 1);
ll12 = _convLL(Zarr, qn1, H, y, n1);
ll10 = _convLL(Zarr, fl10*ones(k_states, 1), H, y, n1);
print "B1_EVAL" 1 0 -12 ll12;
print "B1_FLOOR" 1 ll12 ll10 0;

/* gamma null: constrained arm */
{ bi2, bll2, bq2 } = _b1ArmFit(Zarr, H, y, n1, fmG, fl12*fmG, qsc, qmults, 2, 0, 1, capIters, capTime);

/* unrestricted arm (shared) */
{ biU, bllU, bqU } = _b1ArmFit(Zarr, H, y, n1, zeros(k_states, 1), zeros(k_states, 1), qsc, qmults, 0, 0, 2, capIters, capTime);

/* floor sensitivity of the gamma null: nuisance held at the best null */
if bi2 > 0;
    qq = bq2;
    qq[gi] = fl10*ones(rows(gi), 1);
    print "B1_FLOOR" 2 bll2 _convLL(Zarr, qq, H, y, n1) bi2;
else;
    print "B1_FLOOR" 2 miss(0, 0) miss(0, 0) 0;
endif;

/* frozen smoother call at each null */
{ a1g, aTs, aTf, lls } = _b1SmoothState1(Zarr, qn1, H, y, n1);
print "B1_INIT" 1 0 lls maxc(abs(aTs - aTf)) a1g';
print "B1_NULLQ" 1 qn1';
f = work $+ "/b1a1h1";
save ^f = a1g;
f = work $+ "/b1qnh1";
save ^f = qn1;
if bi2 > 0;
    { a1m, aTs, aTf, lls } = _b1SmoothState1(Zarr, bq2, H, y, n1);
    print "B1_INIT" 2 bi2 lls maxc(abs(aTs - aTf)) a1m';
    print "B1_NULLQ" 2 bq2';
    f = work $+ "/b1a1h2";
    save ^f = a1m;
    f = work $+ "/b1qnh2";
    save ^f = bq2;
endif;
print "B1_OBS_DONE";
