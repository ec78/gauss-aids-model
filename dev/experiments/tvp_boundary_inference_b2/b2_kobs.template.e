/*
** b2_kobs.template.e -- cell K observed evaluation job (0 fits). Global
** null LL at the all-floor Q (1e-12 and 1e-10 x qsc) on the K observed
** data, and the frozen smoother call at the all-floor Q, whose period-1
** smoothed state is K's N0/Ngamma simulation initial state aStar (saved).
** Rows: B2_DESIGN, B2_EVAL (tag cell slot 1 0 4), B2_INIT (tag cell slot
** 0 0 4).
*/
new;
library cmlmt, tsmt, sslib;
#include b2_includes.inc
dataSeed = __DATASEED__;
#include __CELLINC__
cell = __CELL__;
slot = __SLOT__;
work = "__WORK__";
#include b2_head.inc

tg = cell~slot~1~0~4;
print "B2_EVAL" tg -12 _convLL(Zarr, fl12*ones(k_states, 1), H, y, n1);
print "B2_EVAL" tg -10 _convLL(Zarr, fl10*ones(k_states, 1), H, y, n1);
tg = cell~slot~0~0~4;
{ a1, P1, aTs, aTf, lls } = _b2SmoothState1(Zarr, fl12*ones(k_states, 1), H, y, n1);
print "B2_INIT" tg 0 lls maxc(abs(aTs - aTf)) a1';
f = _b2WorkName(work, "astar", tg);
save ^f = a1;
print "B2_JOB_DONE";
