/*
** d5_g6.e -- PR-202 D5 gate G6 (descriptive, never blocking): both
** stability tiers on the Blanciforti86 food data (n = 4 goods, T = 32),
** set up as tests/quaids_published_validation_test.e's iterated AIDS fit
** (log prices, log food expenditure, log aggregate expenditure as the
** instrument, intcpt = 0, homogenous = 1, maxiter = 100, err = 1e-4), for
** AIDS (linear = 1) and QUAIDS (linear = 0). Truth-free: no labels.
** Outside the evidence envelope (protocol section 2.4).
**
** Run from this directory: C:\gauss26\tgauss.exe -b -x d5_g6.e
** Output (refuses to overwrite): out/g6/m<q>_s0.txt, same layout as the
** synthetic per-seed files (columns.txt), seed = 0, label columns missing.
*/
new;
#include d5_includes.inc;

struct quaidsControl aCtl;
struct quaidsOut qOut;
struct quaidsStabilityMultiStartOut ms;
struct quaidsStabilityDiagOut cd;

t0 = hsec;
data = loadd("../../../tests/fixtures/published/blanciforti86_food32.csv");
w = data[., "wFood1" "wFood2" "wFood3" "wFood4"];
prices = ln(data[., "pFood1" "pFood2" "pFood3" "pFood4"]);
totexp = ln(data[., "xFood"]);
instr = ln(data[., "xAgg"]);
tData = (hsec-t0)/100;
if rows(data) /= 32;
    print "D5 G6: expected 32 rows of Blanciforti86 data -- STOP.";
    end;
endif;

q = 0;
do while q <= 1;
    d5File = "out/g6/m" $+ ftos(q, "%*.*lf", 1, 0) $+ "_s0.txt";
    if filesa(d5File) $/= "";
        print "D5 G6: " $+ d5File $+ " already exists -- refusing to overwrite. STOP.";
        end;
    endif;
    aCtl = quaidsControlCreate;
    aCtl.linear = 1-q;
    aCtl.maxiter = 100;
    aCtl.err = .0001;
    aCtl.homogenous = 1;

    t0 = hsec;
    qOut = quaidsFit(w, 0, prices, totexp, instr, aCtl);
    tFit = (hsec-t0)/100;

    rndseed 20261221;
    r1 = rndn(3, 1)|rndu(2, 1);
    rndseed 20261221;
    t0 = hsec;
    cd = quaidsStabilityDiagnostics(qOut);
    tCheap = (hsec-t0)/100;
    r2 = rndn(3, 1)|rndu(2, 1);
    rngCd = r1 == r2;

    rndseed 20261222;
    r1 = rndn(3, 1)|rndu(2, 1);
    rndseed 20261222;
    t0 = hsec;
    ms = quaidsStabilityMultiStart(w, 0, prices, totexp, instr, aCtl);
    tMulti = (hsec-t0)/100;
    r2 = rndn(3, 1)|rndu(2, 1);
    rngMs = r1 == r2;

    nolab = miss(0, 0);
    row = q|0
        |qOut.converged|qOut.iterations|qOut.maxiter|qOut.finalErr|qOut.symValid|qOut.homogCrit
        |nolab|nolab|nolab
        |ms.status|ms.startStable|ms.applicable|ms.outsideEvidence|ms.nArms|ms.nConverged|ms.nValid
        |ms.nClusters|ms.dominated|ms.critUser|ms.critBest|ms.critGap|ms.bestSource
        |ms.probeRun|ms.probeValid|ms.probeNEligible|ms.probeCrit|ms.probeGap
        |ms.coefTol|ms.shareTol|ms.critTol|ms.minValid
        |cd.status|cd.applicable|cd.outsideEvidence|cd.converged|cd.atIterCap|cd.resultValid|cd.critValid
        |cd.historyCaution|cd.tailRatio|cd.iterFracCaution|cd.iterFrac
        |rngCd|rngMs|tData|tFit|0|tCheap|tMulti;

    fh = fopen(d5File, "w");
    if fh == -1;
        print "D5 G6 I/O ERROR: cannot open " $+ d5File $+ " -- STOP.";
        end;
    endif;
    call fputs(fh, "SEED," $+ strjoin(sprintf("%.17g", row)', ",") $+ "\n");
    a = 1;
    do while a <= 8;
        arow = q|0|a|ms.armConverged[a]|ms.armValid[a]|ms.armIterations[a]
            |ms.armCrit[a]|ms.armCluster[a]|ms.armCoefDist[a]|ms.armShareDist[a];
        call fputs(fh, "ARM," $+ strjoin(sprintf("%.17g", arow)', ",") $+ "\n");
        a = a+1;
    endo;
    call fputs(fh, "MSLABEL," $+ ms.statusLabel $+ "\n");
    call fputs(fh, "CDLABEL," $+ cd.statusLabel $+ "\n");
    call fputs(fh, "DONE\n");
    call close(fh);
    print "D5 G6 m" $+ ftos(q, "%*.*lf", 1, 0) $+ ": multi " $+ ms.statusLabel $+ ", cheap " $+ cd.statusLabel
        $+ ", secs " $+ ftos(tFit+tCheap+tMulti, "%*.*lf", 1, 2);
    q = q+1;
endo;
print "D5 G6 COMPLETE";
