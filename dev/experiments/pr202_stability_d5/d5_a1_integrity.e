/*
** d5_a1_integrity.e -- PR-202 D5 prerequisite 3 (protocol section 8.2):
** the held-out part of A1. Re-runs the BASE configuration of the seed list
** of record (anderson_sweep_output.txt) for H1 = seeds 31-200, both
** models (340 fits): _quaidsSyntheticDGP(3000, seed, q, 1), err 1e-4,
** maxiter 100, homogenous 1, relax 1, b0 0. Fits only: no diagnostic is
** called. d5_a1_check.py compares converged flag, iteration count and
** bucket with the BASE column. Same code as D1's d1_a1_integrity.e except
** the seed range and its guard.
** Run from this directory:
**     C:\gauss26\tgauss.exe -b -x d5_a1_integrity.e > out\a1_console.txt
*/
new;
#include d5_includes.inc;
struct quaidsControl aCtl;
struct quaidsOut qOut;
q = 0;
do while q <= 1;
    seed = 31;
    do while seed <= 200;
        if seed < 31 or seed > 200;
            print "D5 A1: seed" seed "is not in H1 -- STOP.";
            end;
        endif;
        aCtl = quaidsControlCreate;
        aCtl.linear = 1-q;
        aCtl.maxiter = 100;
        aCtl.err = .0001;
        aCtl.homogenous = 1;
        aCtl.relax = 1;
        aCtl.b0 = 0;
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
