new;
#include d1_includes.inc;
/*
** d1_a1_integrity.e -- PR-202 D1 step A1 (dev seeds 1-30 only).
** Re-runs the BASE configuration of the seed list of record
** (anderson_sweep_output.txt): _quaidsSyntheticDGP(3000, seed, q, 1),
** err 1e-4, maxiter 100, homogenous 1, relax 1, and prints one
** machine-readable line per fit. d1_analyze.py --a1 compares every
** line against the BASE column (converged, iterations, bucket).
** Run from this directory: C:\gauss26\tgauss.exe -b -x d1_a1_integrity.e
*/
struct quaidsControl aCtl;
struct quaidsOut qOut;
q = 0;
do while q <= 1;
    seed = 1;
    do while seed <= 30;
        aCtl = quaidsControlCreate;
        aCtl.linear = 1-q;
        aCtl.maxiter = 100;
        aCtl.err = .0001;
        aCtl.homogenous = 1;
        { w, intcpt, prices, totexp, instr, trueParams } = _quaidsSyntheticDGP(3000, seed, q, 1);
        qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
        recErr = maxc(maxc(abs(qOut.bS - trueParams)));
        if qOut.converged == 0;
            bucket = 0;
        elseif recErr > 1.0;
            bucket = 1;
        else;
            bucket = 2;
        endif;
        print "A1ROW," $+ ftos(q,"%*.*lf",1,0) $+ "," $+ ftos(seed,"%*.*lf",1,0) $+ ","
            $+ ftos(qOut.converged,"%*.*lf",1,0) $+ "," $+ ftos(qOut.iterations,"%*.*lf",1,0)
            $+ "," $+ ftos(bucket,"%*.*lf",1,0);
        seed = seed+1;
    endo;
    q = q+1;
endo;
print "A1 RUN COMPLETE";
