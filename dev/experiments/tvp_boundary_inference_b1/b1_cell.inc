/*
** b1_cell.inc -- the one frozen B1 cell: Phase Q0 stage A endpoint
** n1 = 2, tobs 200, data seed dataSeed (1001 in the study;
** the reserve seed 1101 only in the pre-freeze smoke), oracle H, Phase C true-Q scale 0.01.
** Builds the observed data and design through Q0's own q0_data.inc and
** q0_design.inc (included read-only, hashes checked against Q0's
** FREEZE.sha256 by run_b1.ps1), then the frozen B1 constants.
** Outputs (besides Q0's): qsc, fl12, fl10, qmults, gi, fmG.
*/
mode = 1;
n1Cell = 2;
tobs = 200;
seed = dataSeed;
harm = 1;
qscale = 0.01;
#include ../tvp_q_identification/q0_data.inc
#include ../tvp_q_identification/q0_design.inc
qsc = 0.1*meanc(diag(H));
fl12 = 1e-12*qsc;
fl10 = 1e-10*qsc;
qmults = 0.1|1|10;
gi = _b1GroupIdx(n1, 2);
fmG = zeros(k_states, 1);
fmG[gi] = ones(rows(gi), 1);
