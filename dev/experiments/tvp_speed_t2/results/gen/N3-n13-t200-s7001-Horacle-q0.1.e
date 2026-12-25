/*
** t2_fit.template.e -- one T2 DGP cell per job (protocol sections 3 and
** 5): one Phase C known-truth dataset and start, fitted by arm SHIP and
** arm BFGS, three timed repetitions each in the fixed order
** SHIP BFGS | BFGS SHIP | SHIP BFGS, after the reference probe and one
** untimed warm-up evaluation per arm. run_t2.ps1 substitutes 3,
** 200, 7001, 1 (1 oracle true H, 2 static H), 0.1,
** 500, 600, 0.01 and 50, and runs the
** generated copy (results/gen/) from this directory.
*/
new;
library cmlmt, tsmt, sslib;
#include t2_includes.inc

mode = 1;
n1Cell = 3;
tobs = 200;
seed = 7001;
harm = 1;
qmult = 0.1;
capIters = 500;
capTime = 600;
qscale = 0.01;
nRef = 50;
arms = 0|1|1|0|0|1;
reps = 1|1|2|2|3|3;

#include t2_job.inc
