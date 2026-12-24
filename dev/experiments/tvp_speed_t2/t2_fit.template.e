/*
** t2_fit.template.e -- one T2 DGP cell per job (protocol sections 3 and
** 5): one Phase C known-truth dataset and start, fitted by arm SHIP and
** arm BFGS, three timed repetitions each in the fixed order
** SHIP BFGS | BFGS SHIP | SHIP BFGS, after the reference probe and one
** untimed warm-up evaluation per arm. run_t2.ps1 substitutes __N1__,
** __TOBS__, __SEED__, __HARM__ (1 oracle true H, 2 static H), __QMULT__,
** __MAXITERS__, __MAXTIME__, __QSCALE__ and __NREF__, and runs the
** generated copy (results/gen/) from this directory.
*/
new;
library cmlmt, tsmt, sslib;
#include t2_includes.inc

mode = 1;
n1Cell = __N1__;
tobs = __TOBS__;
seed = __SEED__;
harm = __HARM__;
qmult = __QMULT__;
capIters = __MAXITERS__;
capTime = __MAXTIME__;
qscale = __QSCALE__;
nRef = __NREF__;
arms = 0|1|1|0|0|1;
reps = 1|1|2|2|3|3;

#include t2_job.inc
