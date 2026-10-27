/*
** b3_replay.template.e -- replay check for one cell-E design (slot).
** Derived from B2's b2_replay.template.e: cell K and the INV-F I2 member
** are removed and kind 3 is the B3 oracle draw. Regenerates every listed
** simulated dataset (rows cell~slot~hyp~r~kind~sseed~oseed) from its
** frozen seeds and saved inputs and compares it with the dataset the
** fitting job saved:
**   kind 1 outer: initial state aStar, Q = qNg (outer streams);
**   kind 2 warp: saved theta_hat and a1 of the outer job (boot streams);
**   kind 3 oracle: initial state aStar, Q = qNg (boot streams).
** Any nonzero difference fails replay. Rows: B2_REPLAY cell slot hyp r
** kind maxAbsDiff.
*/
new;
library cmlmt, tsmt, sslib;
#include b3_includes.inc
dataSeed = __DATASEED__;
#include __CELLINC__
cell = __CELL__;
slot = __SLOT__;
work = "__WORK__";
lst = __LIST__;
#include b3_head.inc

i = 1;
do while i <= rows(lst);
    tg = lst[i, 1:5];
    kind = tg[5];
    tgo = tg[1:4]~1;
    if kind == 2;
        f = _b2WorkName(work, "nq", tgo);
        load qn = ^f;
        f = _b2WorkName(work, "a1", tgo);
        load a1 = ^f;
        { yr, sr } = _b2Simulate(Zarr, a1, qn, H, lst[i, 6], lst[i, 7]);
    else;
        { yr, sr } = _b2Simulate(Zarr, aStar, qNg, H, lst[i, 6], lst[i, 7]);
    endif;
    f = _b2WorkName(work, "y", tg);
    load ys = ^f;
    print "B2_REPLAY" tg maxc(maxc(abs(yr - ys)));
    i = i + 1;
endo;
print "B2_JOB_DONE";
