/*
** b3_inve.template.e -- gate INV-E-lite (evaluation only, 0 fits), cell E,
** slot 1. Derived from B2's b2_inve.template.e with the I2 draw
** removed (B3 has no init_draw stream): for each listed fresh B3 outer
** dataset (rows hyp~r~sseed~oseed, hyp 2 only: the B3 outer streams) it
** regenerates y exactly as the B3 outer job does (Ngamma, initial state
** aStar), runs the frozen smoother call at qNgFl (the Ngamma truth with
** gamma at the 1e-12 floor), and evaluates the exact-diffuse LL at three
** fixed Q (qid 1 all-floor fl12, qid 2 qNgFl, qid 3 interior qInt) for y
** and y + X c, with
**   cid 2      c = aStar - a1             (a* - a_{1|T})
**   cid 2+j    c = 0.1 * e_j, j = 1..k    (unit shifts)
** (cid 1, the B2 I2-draw shift, is not evaluated). B2 row tags are kept.
** Rows: B2_DESIGN, B2_INVSIM cell slot hyp r sseed oseed sum(y) sum|y|
** sum(states), B2_INVE cell slot hyp r qid cid ll0 ll1 dll.
*/
new;
library cmlmt, tsmt, sslib;
#include b3_includes.inc
dataSeed = 1001;
#include b3_cell.inc
cell = 1;
slot = 1;
lst = (2~1~81121001~81122001)|(2~2~81121002~81122002)|(2~3~81121003~81122003)|(2~4~81121004~81122004)|(2~5~81121005~81122005)|(2~6~81121006~81122006)|(2~7~81121007~81122007)|(2~8~81121008~81122008)|(2~9~81121009~81122009)|(2~10~81121010~81122010);
#include b3_head.inc

qs = (fl12*ones(k_states, 1))~qNgFl~qInt;
i = 1;
do while i <= rows(lst);
    hyp = lst[i, 1];
    rr = lst[i, 2];
    { ys, ss } = _b2Simulate(Zarr, aStar, qNg, H, lst[i, 3], lst[i, 4]);
    { a1, P1, aTs, aTf, lls } = _b2SmoothState1(Zarr, qNgFl, H, ys, n1);
    print "B2_INVSIM" cell slot hyp rr lst[i, 3] lst[i, 4] sumc(sumc(ys)) sumc(sumc(abs(ys))) sumc(sumc(ss));
    cs = (aStar - a1)~(0.1*eye(k_states));
    j = 1;
    do while j <= cols(qs);
        ll0 = _convLL(Zarr, qs[., j], H, ys, n1);
        c = 1;
        do while c <= cols(cs);
            ll1 = _convLL(Zarr, qs[., j], H, _b2ShiftY(Zarr, ys, cs[., c]), n1);
            cid = c + 1;
            print "B2_INVE" cell slot hyp rr j cid ll0 ll1 ll1 - ll0;
            c = c + 1;
        endo;
        j = j + 1;
    endo;
    i = i + 1;
endo;
print "B2_JOB_DONE";
