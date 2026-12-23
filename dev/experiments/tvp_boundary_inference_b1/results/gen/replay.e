/*
** b1_replay.template.e -- B1 replay check. Regenerates every simulated
** replicate dataset from its seed-table pair ((1~1~51001~52001)|(1~2~51002~52002)|(1~3~51003~52003)|(1~4~51004~52004)|(1~5~51005~52005)|(1~6~51006~52006)|(1~7~51007~52007)|(2~1~53001~54001)|(2~2~53002~54002)|(2~3~53003~54003)|(2~4~53004~54004)|(2~5~53005~54005)|(2~6~53006~54006)|(2~7~53007~54007), rows
** hyp~b~sseed~oseed) and compares it with the dataset the replicate job
** saved and fitted. Any nonzero difference fails replay.
** Tagged rows: B1_REPLAY hyp b maxAbsDiff.
*/
new;
library cmlmt, tsmt, sslib;
#include b1_includes.inc
dataSeed = 1001;
#include b1_cell.inc

work = "C:/Users/Owner/orca/workspaces/gauss-aids-model/tvp-boundary-inference-b0/dev/experiments/tvp_boundary_inference_b1/results/work";
lst = (1~1~51001~52001)|(1~2~51002~52002)|(1~3~51003~52003)|(1~4~51004~52004)|(1~5~51005~52005)|(1~6~51006~52006)|(1~7~51007~52007)|(2~1~53001~54001)|(2~2~53002~54002)|(2~3~53003~54003)|(2~4~53004~54004)|(2~5~53005~54005)|(2~6~53006~54006)|(2~7~53007~54007);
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
