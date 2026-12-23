/*
** b2_ksim.template.e -- one cell-K null replicate dataset (0 fits). hyp 1
** N0 (Q exactly 0), hyp 2 Ngamma (K observed gamma-null alpha/beta, gamma
** exactly 0); initial state aStar saved by b2_kobs; outer streams
** __SSEED__/__OSEED__. Saves y (tag cell slot hyp r 1) for b2_karm and
** replay. Rows: B2_DESIGN, B2_SIM.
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
sseed = __SSEED__;
oseed = __OSEED__;
work = "__WORK__";
#include b2_head.inc

f = _b2WorkName(work, "astar", cell~slot~0~0~4);
load aK = ^f;
if hyp == 1;
    qn = qN0;
else;
    f = _b2WorkName(work, "kngq", cell~slot~2~0~4);
    load qn = ^f;
endif;
tg = cell~slot~hyp~rr~1;
{ ysim, ssim } = _b2Simulate(Zarr, aK, qn, H, sseed, oseed);
f = _b2WorkName(work, "y", tg);
save ^f = ysim;
print "B2_SIM" tg sseed oseed sumc(sumc(ysim)) sumc(sumc(abs(ysim))) sumc(sumc(ssim));
print "B2_JOB_DONE";
