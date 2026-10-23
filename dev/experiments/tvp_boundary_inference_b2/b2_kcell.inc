/*
** b2_kcell.inc -- cell K (boundary-heavy, cost/failure only): the P6
** anchor, quaidsExampleData(500, 204), first four goods (n1 = 3, 12
** states), static H from the homogeneous LA-AIDS fit (Q0 ANCHOR rule,
** q0_data.inc mode 2), held fixed. dataSeed is set by the including job
** (204). Outputs: as b2_cell.inc except aStar and the Ngamma Q, which K
** takes from its observed jobs (saved work files), and qInt/qNgFl, which
** K does not use.
*/
mode = 2;
n1Cell = 3;
tobs = 500;
seed = dataSeed;
harm = 2;
qscale = 0.01;
#include ../tvp_q_identification/q0_data.inc
#include ../tvp_q_identification/q0_design.inc
qsc = 0.1*meanc(diag(H));
fl12 = 1e-12*qsc;
fl10 = 1e-10*qsc;
qmults = 0.1|1|10;
gi = _b2GroupIdx(n1, 2);
fmG = zeros(k_states, 1);
fmG[gi] = ones(rows(gi), 1);
tolLL = 1e-6*tobs;
tolLR = 2*tolLL;
qN0 = zeros(k_states, 1);
