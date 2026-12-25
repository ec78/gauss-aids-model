/*
** t2_anchor.template.e -- one T2 anchor cell per job (protocol sections 3
** and 5): the P6 anchor (quaidsExampleData(500, 204), first n1+1 goods,
** example-14 static H via quaidsFit(), Phase C mode 2) at one start, one
** timed repetition per arm (SHIP then BFGS), after the reference probe
** and one untimed warm-up evaluation per arm. run_t2.ps1 substitutes
** __N1__, __TOBS__, __SEED__, __QMULT__, __MAXITERS__ (Phase C's anchor
** caps: 2000 at n1 = 3, 500 at n1 = 4), __MAXTIME__ and __NREF__.
*/
new;
library cmlmt, tsmt, sslib;
#include t2_includes.inc

mode = 2;
n1Cell = __N1__;
tobs = __TOBS__;
seed = __SEED__;
harm = 2;
qmult = __QMULT__;
capIters = __MAXITERS__;
capTime = __MAXTIME__;
qscale = 0;
nRef = __NREF__;
arms = 0|1;
reps = 1|1;

#include t2_job.inc
