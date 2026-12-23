/*
** b2_cell.inc -- cell E (calibration): Phase C DGP design, n1 = 2,
** tobs 200, oracle H, Phase C true-Q scale 0.01, design (data) seed
** dataSeed set by the including job (1001..1004 by slot in the study; the
** reserve seed 1101 only in pre-freeze smoke). Builds Z through Q0's own
** q0_data.inc and q0_design.inc (read-only, hash-checked), then the frozen
** B2 constants. Outputs (besides Q0's): qsc, fl12, fl10, qmults, gi, fmG,
** aStar (N0/Ngamma initial state), qN0 (N0 Q: all exactly zero), qNg
** (Ngamma Q: alpha 1e-7, gamma exactly 0, beta 1e-6), qNgFl (qNg with
** gamma at fl12), qInt (interior Q: Phase C truth), tolLL, tolLR.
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
gi = _b2GroupIdx(n1, 2);
fmG = zeros(k_states, 1);
fmG[gi] = ones(rows(gi), 1);
tolLL = 1e-6*tobs;
tolLR = 2*tolLL;
aStar = _convState0(n1);
qN0 = zeros(k_states, 1);
qInt = _convTrueQ(n1, qscale);
qNg = qInt;
qNg[gi] = zeros(rows(gi), 1);
qNgFl = qNg;
qNgFl[gi] = fl12*ones(rows(gi), 1);
