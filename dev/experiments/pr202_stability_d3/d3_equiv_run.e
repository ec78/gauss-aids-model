/*
** d3_equiv_run.e -- PR-202 D3: run the implemented diagnostic on the DEV
** seeds 1-30 (both models) and write one CSV row per seed and per arm, for
** d3_equiv_check.py to compare against the frozen D1 outputs (protocol
** section 8.2 item 4). Dev seeds only: any other seed stops the run before
** data are generated. Run from this directory:
**     tgauss -b -x d3_equiv_run.e
** Output (refuses to overwrite): out/seeds_m<q>.csv, out/arms_m<q>.csv.
*/
new;
#include d3_includes.inc;

struct quaidsControl aCtl;
struct quaidsOut qOut;
struct quaidsStabilityMultiStartOut ms;
struct quaidsStabilityDiagOut cd;

if filesa("out/seeds_m0.csv") $/= "" or filesa("out/seeds_m1.csv") $/= ""
    or filesa("out/arms_m0.csv") $/= "" or filesa("out/arms_m1.csv") $/= "";
    print "D3: output files already exist -- delete them to rerun. STOP.";
    end;
endif;

seeds = seqa(1, 1, 30);
q = 0;
do while q <= 1;
    fSeeds = "out/seeds_m" $+ ftos(q, "%*.*lf", 1, 0) $+ ".csv";
    fArms = "out/arms_m" $+ ftos(q, "%*.*lf", 1, 0) $+ ".csv";
    si = 1;
    do while si <= rows(seeds);
        seed = seeds[si];
        if seed < 1 or seed > 30;
            print "D3: seed" seed "is not a development seed -- STOP.";
            end;
        endif;
        aCtl = quaidsControlCreate;
        aCtl.linear = 1-q;
        aCtl.maxiter = 100;
        aCtl.err = .0001;
        aCtl.homogenous = 1;
        { w, intcpt, prices, totexp, instr, trueParams } = _quaidsSyntheticDGP(3000, seed, q, 1);

        t0 = hsec;
        ms = quaidsStabilityMultiStart(w, intcpt, prices, totexp, instr, aCtl);
        tMulti = (hsec-t0)/100;
        qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
        cd = quaidsStabilityDiagnostics(qOut);

        call _pilotAppendRow(fSeeds, q|seed|ms.status|ms.startStable|ms.applicable|ms.outsideEvidence
            |ms.nArms|ms.nConverged|ms.nValid|ms.nClusters|ms.dominated
            |ms.critUser|ms.critBest|ms.critGap|ms.bestSource
            |ms.probeRun|ms.probeValid|ms.probeNEligible|ms.probeCrit|ms.probeGap
            |cd.status|cd.converged|cd.atIterCap|cd.resultValid|cd.critValid
            |cd.historyCaution|cd.tailRatio|cd.iterFracCaution|cd.iterFrac|tMulti);
        a = 1;
        do while a <= 8;
            call _pilotAppendRow(fArms, q|seed|a|ms.armConverged[a]|ms.armValid[a]|ms.armIterations[a]
                |ms.armCrit[a]|ms.armCluster[a]|ms.armCoefDist[a]|ms.armShareDist[a]);
            a = a+1;
        endo;
        print "D3 m" q "seed" seed "status" ms.status ms.statusLabel "stable" ms.startStable
            "gap" ms.critGap "cheap" cd.status "secs" tMulti;
        si = si+1;
    endo;
    q = q+1;
endo;
print "D3 EQUIVALENCE RUN COMPLETE";
