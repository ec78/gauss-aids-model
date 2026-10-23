/*
** b2_karm.template.e -- one cell-K optimized arm (3 starts) per GAUSS job
** (protocol: K runs one arm per job). __KIND__ 4 = the K observed data,
** 1 = the K null replicate saved by b2_ksim (tag cell slot hyp r 1).
** __ARM__ 1 gamma-null (gamma at fl12), 2 unrestricted, 3 reoptimized
** floor arm (gamma at fl10). For the observed gamma-null arm the best
** valid null Q with its gamma elements set exactly to 0 is saved as K's
** Ngamma Q (no known truth exists at K). For the global replicate's
** unrestricted arm the all-floor null LL is evaluated first.
** Rows: B2_DESIGN, B2_EVAL, B2_FITSTART/B2_FIT/B2_Q, B2_NULLQ.
*/
new;
library cmlmt, tsmt, sslib;
#include b2_includes.inc
dataSeed = __DATASEED__;
#include __CELLINC__
cell = __CELL__;
slot = __SLOT__;
hyp = __HYP__;
rr = __R__;
kind = __KIND__;
arm = __ARM__;
capIters = __CAPITERS__;
capTime = __CAPTIME__;
work = "__WORK__";
#include b2_head.inc

tg = cell~slot~hyp~rr~kind;
if kind == 4;
    yy = y;
else;
    f = _b2WorkName(work, "y", cell~slot~hyp~rr~1);
    load yy = ^f;
    if hyp == 1 and arm == 2;
        print "B2_EVAL" tg -12 _convLL(Zarr, fl12*ones(k_states, 1), H, yy, n1);
        print "B2_EVAL" tg -10 _convLL(Zarr, fl10*ones(k_states, 1), H, yy, n1);
    endif;
endif;
if arm == 1;
    { bi, bll, bq } = _b2ArmFit(Zarr, H, yy, n1, fmG, fl12*fmG, qsc, qmults, tg, 1, capIters, capTime);
    if kind == 4 and bi > 0;
        kq = bq;
        kq[gi] = zeros(rows(gi), 1);
        print "B2_NULLQ" tg bq';
        f = _b2WorkName(work, "kngq", tg);
        save ^f = kq;
    endif;
elseif arm == 2;
    { bi, bll, bq } = _b2ArmFit(Zarr, H, yy, n1, zeros(k_states, 1), zeros(k_states, 1), qsc, qmults, tg, 2, capIters, capTime);
else;
    { bi, bll, bq } = _b2ArmFit(Zarr, H, yy, n1, fmG, fl10*fmG, qsc, qmults, tg, 3, capIters, capTime);
endif;
print "B2_JOB_DONE";
