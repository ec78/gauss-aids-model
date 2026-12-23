/*
** b1_replay.template.e -- B1 replay check. Regenerates every simulated
** replicate dataset from its seed-table pair (__LIST__, rows
** hyp~b~sseed~oseed) and compares it with the dataset the replicate job
** saved and fitted. Any nonzero difference fails replay.
** Tagged rows: B1_REPLAY hyp b maxAbsDiff.
*/
new;
library cmlmt, tsmt, sslib;
#include b1_includes.inc
dataSeed = __DATASEED__;
#include b1_cell.inc

work = "__WORK__";
lst = __LIST__;
format /re 24,16;
i = 1;
do while i <= rows(lst);
    hyp = lst[i, 1];
    f = work $+ "/b1a1h" $+ ftos(hyp, "%*.*lf", 1, 0);
    load a1 = ^f;
    f = work $+ "/b1qnh" $+ ftos(hyp, "%*.*lf", 1, 0);
    load qn = ^f;
    { yr, sr } = _b1Simulate(Zarr, a1, qn, H, lst[i, 3], lst[i, 4]);
    f = work $+ "/b1yh" $+ ftos(hyp, "%*.*lf", 1, 0) $+ "b" $+ ftos(lst[i, 2], "%*.*lf", 1, 0);
    load ys = ^f;
    print "B1_REPLAY" hyp lst[i, 2] maxc(maxc(abs(yr - ys)));
    i = i + 1;
endo;
print "B1_REPLAY_DONE";
