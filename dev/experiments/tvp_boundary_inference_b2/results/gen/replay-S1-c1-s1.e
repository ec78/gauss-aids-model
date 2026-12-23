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
dataSeed = 1001;
#include b2_cell.inc
cell = 1;
slot = 1;
work = "C:/Users/Owner/orca/workspaces/gauss-aids-model/tvp-boundary-inference-b0/dev/experiments/tvp_boundary_inference_b2/results/work";
lst = (1~1~1~11~1~71111011~71112011~71115011)|(1~1~2~11~1~71121011~71122011~71125011)|(1~1~2~11~2~71123011~71124011~71125011)|(1~1~1~12~1~71111012~71112012~71115012)|(1~1~2~12~1~71121012~71122012~71125012)|(1~1~2~12~2~71123012~71124012~71125012)|(1~1~1~13~1~71111013~71112013~71115013)|(1~1~2~13~1~71121013~71122013~71125013)|(1~1~2~13~2~71123013~71124013~71125013)|(1~1~1~14~1~71111014~71112014~71115014)|(1~1~2~14~1~71121014~71122014~71125014)|(1~1~2~14~2~71123014~71124014~71125014)|(1~1~1~15~1~71111015~71112015~71115015)|(1~1~2~15~1~71121015~71122015~71125015)|(1~1~2~15~2~71123015~71124015~71125015)|(1~1~1~16~1~71111016~71112016~71115016)|(1~1~2~16~1~71121016~71122016~71125016)|(1~1~2~16~2~71123016~71124016~71125016)|(1~1~1~17~1~71111017~71112017~71115017)|(1~1~2~17~1~71121017~71122017~71125017)|(1~1~2~17~2~71123017~71124017~71125017)|(1~1~1~18~1~71111018~71112018~71115018)|(1~1~2~18~1~71121018~71122018~71125018)|(1~1~2~18~2~71123018~71124018~71125018)|(1~1~1~19~1~71111019~71112019~71115019)|(1~1~2~19~1~71121019~71122019~71125019)|(1~1~2~19~2~71123019~71124019~71125019)|(1~1~1~20~1~71111020~71112020~71115020)|(1~1~2~20~1~71121020~71122020~71125020)|(1~1~2~20~2~71123020~71124020~71125020)|(1~1~1~21~1~71111021~71112021~71115021)|(1~1~2~21~1~71121021~71122021~71125021)|(1~1~2~21~2~71123021~71124021~71125021)|(1~1~1~22~1~71111022~71112022~71115022)|(1~1~2~22~1~71121022~71122022~71125022)|(1~1~2~22~2~71123022~71124022~71125022)|(1~1~1~23~1~71111023~71112023~71115023)|(1~1~2~23~1~71121023~71122023~71125023)|(1~1~2~23~2~71123023~71124023~71125023)|(1~1~1~24~1~71111024~71112024~71115024)|(1~1~2~24~1~71121024~71122024~71125024)|(1~1~2~24~2~71123024~71124024~71125024)|(1~1~1~25~1~71111025~71112025~71115025)|(1~1~2~25~1~71121025~71122025~71125025)|(1~1~2~25~2~71123025~71124025~71125025);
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
