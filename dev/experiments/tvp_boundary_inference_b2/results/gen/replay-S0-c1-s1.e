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
lst = (1~1~1~1~1~71111001~71112001~71115001)|(1~1~2~1~1~71121001~71122001~71125001)|(1~1~2~1~2~71123001~71124001~71125001)|(1~1~1~1~3~71111001~71112001~71115001)|(1~1~2~1~3~71123001~71124001~71125001)|(1~1~1~2~1~71111002~71112002~71115002)|(1~1~2~2~1~71121002~71122002~71125002)|(1~1~2~2~2~71123002~71124002~71125002)|(1~1~1~2~3~71111002~71112002~71115002)|(1~1~2~2~3~71123002~71124002~71125002)|(1~1~1~3~1~71111003~71112003~71115003)|(1~1~2~3~1~71121003~71122003~71125003)|(1~1~2~3~2~71123003~71124003~71125003)|(1~1~1~3~3~71111003~71112003~71115003)|(1~1~2~3~3~71123003~71124003~71125003)|(1~1~1~4~1~71111004~71112004~71115004)|(1~1~2~4~1~71121004~71122004~71125004)|(1~1~2~4~2~71123004~71124004~71125004)|(1~1~1~4~3~71111004~71112004~71115004)|(1~1~2~4~3~71123004~71124004~71125004)|(1~1~1~5~1~71111005~71112005~71115005)|(1~1~2~5~1~71121005~71122005~71125005)|(1~1~2~5~2~71123005~71124005~71125005)|(1~1~1~5~3~71111005~71112005~71115005)|(1~1~2~5~3~71123005~71124005~71125005)|(1~1~1~6~1~71111006~71112006~71115006)|(1~1~2~6~1~71121006~71122006~71125006)|(1~1~2~6~2~71123006~71124006~71125006)|(1~1~1~6~3~71111006~71112006~71115006)|(1~1~2~6~3~71123006~71124006~71125006)|(1~1~1~7~1~71111007~71112007~71115007)|(1~1~2~7~1~71121007~71122007~71125007)|(1~1~2~7~2~71123007~71124007~71125007)|(1~1~1~7~3~71111007~71112007~71115007)|(1~1~2~7~3~71123007~71124007~71125007)|(1~1~1~8~1~71111008~71112008~71115008)|(1~1~2~8~1~71121008~71122008~71125008)|(1~1~2~8~2~71123008~71124008~71125008)|(1~1~1~8~3~71111008~71112008~71115008)|(1~1~2~8~3~71123008~71124008~71125008)|(1~1~1~9~1~71111009~71112009~71115009)|(1~1~2~9~1~71121009~71122009~71125009)|(1~1~2~9~2~71123009~71124009~71125009)|(1~1~1~9~3~71111009~71112009~71115009)|(1~1~2~9~3~71123009~71124009~71125009)|(1~1~1~10~1~71111010~71112010~71115010)|(1~1~2~10~1~71121010~71122010~71125010)|(1~1~2~10~2~71123010~71124010~71125010)|(1~1~1~10~3~71111010~71112010~71115010)|(1~1~2~10~3~71123010~71124010~71125010);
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
