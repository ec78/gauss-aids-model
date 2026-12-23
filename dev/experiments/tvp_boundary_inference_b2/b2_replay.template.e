/*
** b2_replay.template.e -- replay check for one (cell, slot) design.
** Regenerates every listed simulated dataset (rows cell~slot~hyp~r~kind~
** sseed~oseed~iseed) from its frozen seeds and saved inputs and compares
** it with the dataset the fitting job saved:
**   kind 1 outer: initial state aStar (E: cell constant; K: saved from
**          the K observed job), Q = qN0 (hyp 1) or the Ngamma Q (E: qNg;
**          K: saved from the K observed gamma-null arm);
**   kind 2 warp: saved theta_hat and a1 of the outer gamma job;
**   kind 3 INV-F I2 member: I2 draw from the saved (a1, P1), Q = qN0
**          (hyp 1) or the saved theta_hat (hyp 2).
** Any nonzero difference fails replay. Rows: B2_REPLAY cell slot hyp r
** kind maxAbsDiff.
*/
new;
library cmlmt, tsmt, sslib;
#include b2_includes.inc
dataSeed = __DATASEED__;
#include __CELLINC__
cell = __CELL__;
slot = __SLOT__;
work = "__WORK__";
lst = __LIST__;
#include b2_head.inc

if cell == 2;
    f = _b2WorkName(work, "astar", cell~slot~0~0~4);
    load aStar = ^f;
    f = _b2WorkName(work, "kngq", cell~slot~2~0~4);
    load qNg = ^f;
endif;
i = 1;
do while i <= rows(lst);
    tg = lst[i, 1:5];
    hyp = tg[3];
    kind = tg[5];
    tgo = tg[1:4]~1;
    if kind == 1;
        if hyp == 1;
            { yr, sr } = _b2Simulate(Zarr, aStar, qN0, H, lst[i, 6], lst[i, 7]);
        else;
            { yr, sr } = _b2Simulate(Zarr, aStar, qNg, H, lst[i, 6], lst[i, 7]);
        endif;
    elseif kind == 2;
        f = _b2WorkName(work, "nq", tgo);
        load qn = ^f;
        f = _b2WorkName(work, "a1", tgo);
        load a1 = ^f;
        { yr, sr } = _b2Simulate(Zarr, a1, qn, H, lst[i, 6], lst[i, 7]);
    else;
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
        { d, okd, evi } = _b2I2Draw(a1, P1, lst[i, 8]);
        { yr, sr } = _b2Simulate(Zarr, d, qn, H, lst[i, 6], lst[i, 7]);
    endif;
    f = _b2WorkName(work, "y", tg);
    load ys = ^f;
    print "B2_REPLAY" tg maxc(maxc(abs(yr - ys)));
    i = i + 1;
endo;
print "B2_JOB_DONE";
