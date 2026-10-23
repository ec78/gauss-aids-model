/*
** b2_inve.template.e -- gate INV-E (evaluation only, 0 fits), cell E,
** slot 1. For each listed outer dataset (rows hyp~r~sseed~oseed~
** iseed: the frozen outer streams and init_draw stream) it regenerates y
** exactly as the outer job does (N0 for hyp 1, Ngamma for hyp 2, initial
** state aStar), runs the frozen smoother call at the hypothesis's
** floor-version true null (hyp 1: all elements at fl12; hyp 2: qNgFl),
** draws the I2 initial state d from N(a1, P1), and evaluates the
** exact-diffuse LL at three fixed Q (qid 1 all-floor fl12, qid 2 qNgFl,
** qid 3 interior qInt) for y and y + X c, with
**   cid 1      c = d - a1                 (I2 minus I1 draw)
**   cid 2      c = aStar - a1             (a* - a_{1|T})
**   cid 2+j    c = 0.1 * e_j, j = 1..k    (unit shifts)
** Rows: B2_DESIGN, B2_INVSIM cell slot hyp r sseed oseed sum(y) sum|y|
** sum(states), B2_INVDRAW cell slot hyp r iseed ok evmin evmax evrank d',
** B2_INVE cell slot hyp r qid cid ll0 ll1 dll.
*/
new;
library cmlmt, tsmt, sslib;
#include b2_includes.inc
dataSeed = 1001;
#include b2_cell.inc
cell = 1;
slot = 1;
lst = (1~1~71111001~71112001~71115001)|(1~2~71111002~71112002~71115002)|(1~3~71111003~71112003~71115003)|(1~4~71111004~71112004~71115004)|(1~5~71111005~71112005~71115005)|(1~6~71111006~71112006~71115006)|(1~7~71111007~71112007~71115007)|(1~8~71111008~71112008~71115008)|(1~9~71111009~71112009~71115009)|(1~10~71111010~71112010~71115010)|(2~1~71121001~71122001~71125001)|(2~2~71121002~71122002~71125002)|(2~3~71121003~71122003~71125003)|(2~4~71121004~71122004~71125004)|(2~5~71121005~71122005~71125005)|(2~6~71121006~71122006~71125006)|(2~7~71121007~71122007~71125007)|(2~8~71121008~71122008~71125008)|(2~9~71121009~71122009~71125009)|(2~10~71121010~71122010~71125010);
#include b2_head.inc

qs = (fl12*ones(k_states, 1))~qNgFl~qInt;
i = 1;
do while i <= rows(lst);
    hyp = lst[i, 1];
    rr = lst[i, 2];
    if hyp == 1;
        { ys, ss } = _b2Simulate(Zarr, aStar, qN0, H, lst[i, 3], lst[i, 4]);
        { a1, P1, aTs, aTf, lls } = _b2SmoothState1(Zarr, fl12*ones(k_states, 1), H, ys, n1);
    else;
        { ys, ss } = _b2Simulate(Zarr, aStar, qNg, H, lst[i, 3], lst[i, 4]);
        { a1, P1, aTs, aTf, lls } = _b2SmoothState1(Zarr, qNgFl, H, ys, n1);
    endif;
    print "B2_INVSIM" cell slot hyp rr lst[i, 3] lst[i, 4] sumc(sumc(ys)) sumc(sumc(abs(ys))) sumc(sumc(ss));
    { d, okd, evi } = _b2I2Draw(a1, P1, lst[i, 5]);
    print "B2_INVDRAW" cell slot hyp rr lst[i, 5] okd evi d';
    cs = (d - a1)~(aStar - a1)~(0.1*eye(k_states));
    j = 1;
    do while j <= cols(qs);
        ll0 = _convLL(Zarr, qs[., j], H, ys, n1);
        c = 1;
        do while c <= cols(cs);
            if okd or c > 1;
                ll1 = _convLL(Zarr, qs[., j], H, _b2ShiftY(Zarr, ys, cs[., c]), n1);
            else;
                ll1 = miss(0, 0);
            endif;
            print "B2_INVE" cell slot hyp rr j c ll0 ll1 ll1 - ll0;
            c = c + 1;
        endo;
        j = j + 1;
    endo;
    i = i + 1;
endo;
print "B2_JOB_DONE";
