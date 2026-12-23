/*
** d5_seed.template.e -- PR-202 D5: one synthetic seed, one model, one fresh
** tgauss process. run_d5.ps1 copies this file to jobs/<mode>_m<q>_s<seed>.e
** with the three tokens below replaced, and runs it from this directory.
** Do not run the template itself (the tokens make it fail to compile).
**
** Protocol: dev/PR202_STABILITY_D2_PROTOCOL.md (v1, frozen), sections 6-8.
** The diagnostic is the SHIPPED code: src/quaidsstability.src
** (quaidsStabilityMultiStart, quaidsStabilityDiagnostics) via
** d5_includes.inc. The labels are the frozen d1_lib.src _d1Labels
** (protocol section 6), computed by this harness from the truth, never
** by the diagnostic.
**
** Seed guard (protocol section 8.2 item 5): the seed must belong to the
** requested set, checked here before any data are generated. Sets:
**   dev = 1-30, H1 = 31-200, H2 = 6001-6200,
**   det = {31, 115, 200, 6001, 6100, 6200} (G4 rerun).
** Anything else -- including the revision block 6201-6400 -- stops.
**
** Output (refuses to overwrite): out/<mode>/m<q>_s<seed>.txt with
**   SEED,<numbers>   one line, columns in columns.txt
**   ARM,<numbers>    eight lines
**   MSLABEL,<multi-start statusLabel>
**   CDLABEL,<cheap-tier statusLabel>
**   DONE
** Numbers are printed with %.17g (round-trip exact); missing is ".".
*/
new;
#include d5_includes.inc;

d5Mode = "__MODE__";
d5Model = __MODEL__;
d5Seed = __SEED__;

/* ---------------- seed guard: before any data are read ---------------- */
d5Ok = 0;
if d5Mode $== "dev";
    d5Ok = d5Seed >= 1 and d5Seed <= 30;
elseif d5Mode $== "H1";
    d5Ok = d5Seed >= 31 and d5Seed <= 200;
elseif d5Mode $== "H2";
    d5Ok = d5Seed >= 6001 and d5Seed <= 6200;
elseif d5Mode $== "det";
    d5Ok = sumc(d5Seed .== (31|115|200|6001|6100|6200)) == 1;
endif;
if d5Seed /= round(d5Seed) or (d5Model /= 0 and d5Model /= 1);
    d5Ok = 0;
endif;
if d5Seed >= 6201 and d5Seed <= 6400;
    d5Ok = 0;
endif;
if d5Ok /= 1;
    print "D5 SEED GUARD: seed" d5Seed "model" d5Model "is not in set " $+ d5Mode $+ " -- STOP.";
    end;
endif;

d5File = "out/" $+ d5Mode $+ "/m" $+ ftos(d5Model, "%*.*lf", 1, 0) $+ "_s" $+ ftos(d5Seed, "%*.*lf", 1, 0) $+ ".txt";
if filesa(d5File) $/= "";
    print "D5: " $+ d5File $+ " already exists -- refusing to overwrite. STOP.";
    end;
endif;

struct quaidsControl aCtl;
struct quaidsOut qOut;
struct quaidsStabilityMultiStartOut ms;
struct quaidsStabilityDiagOut cd;

/* protocol section 7: caller configuration */
aCtl = quaidsControlCreate;
aCtl.linear = 1-d5Model;
aCtl.maxiter = 100;
aCtl.err = .0001;
aCtl.homogenous = 1;
aCtl.relax = 1;
aCtl.b0 = 0;

t0 = hsec;
{ w, intcpt, prices, totexp, instr, trueParams } = _quaidsSyntheticDGP(3000, d5Seed, d5Model, 1);
tData = (hsec-t0)/100;

/* caller fit (the fit the user holds; labels and cheap tier read it) */
t0 = hsec;
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
tFit = (hsec-t0)/100;
n1 = cols(prices)-1;
nIntFull = cols(qOut.intcptFull);

/* labels (protocol section 6), from the truth */
t0 = hsec;
{ bsErr, pfErr } = _d1Labels(qOut, trueParams, nIntFull, n1);
tLabels = (hsec-t0)/100;
if qOut.converged == 0;
    bucket = 0;
elseif bsErr > 1.0;
    bucket = 1;
else;
    bucket = 2;
endif;

/* cheap tier, with the caller-RNG check round the call */
rndseed 20261221;
r1 = rndn(3, 1)|rndu(2, 1);
rndseed 20261221;
t0 = hsec;
cd = quaidsStabilityDiagnostics(qOut);
tCheap = (hsec-t0)/100;
r2 = rndn(3, 1)|rndu(2, 1);
rngCd = r1 == r2;

/* multi-start tier, with the caller-RNG check round the call */
rndseed 20261222;
r1 = rndn(3, 1)|rndu(2, 1);
rndseed 20261222;
t0 = hsec;
ms = quaidsStabilityMultiStart(w, intcpt, prices, totexp, instr, aCtl);
tMulti = (hsec-t0)/100;
r2 = rndn(3, 1)|rndu(2, 1);
rngMs = r1 == r2;

row = d5Model|d5Seed
    |qOut.converged|qOut.iterations|qOut.maxiter|qOut.finalErr|qOut.symValid|qOut.homogCrit
    |bsErr|pfErr|bucket
    |ms.status|ms.startStable|ms.applicable|ms.outsideEvidence|ms.nArms|ms.nConverged|ms.nValid
    |ms.nClusters|ms.dominated|ms.critUser|ms.critBest|ms.critGap|ms.bestSource
    |ms.probeRun|ms.probeValid|ms.probeNEligible|ms.probeCrit|ms.probeGap
    |ms.coefTol|ms.shareTol|ms.critTol|ms.minValid
    |cd.status|cd.applicable|cd.outsideEvidence|cd.converged|cd.atIterCap|cd.resultValid|cd.critValid
    |cd.historyCaution|cd.tailRatio|cd.iterFracCaution|cd.iterFrac
    |rngCd|rngMs|tData|tFit|tLabels|tCheap|tMulti;

fh = fopen(d5File, "w");
if fh == -1;
    print "D5 I/O ERROR: cannot open " $+ d5File $+ " -- STOP.";
    end;
endif;
call fputs(fh, "SEED," $+ strjoin(sprintf("%.17g", row)', ",") $+ "\n");
a = 1;
do while a <= 8;
    arow = d5Model|d5Seed|a|ms.armConverged[a]|ms.armValid[a]|ms.armIterations[a]
        |ms.armCrit[a]|ms.armCluster[a]|ms.armCoefDist[a]|ms.armShareDist[a];
    call fputs(fh, "ARM," $+ strjoin(sprintf("%.17g", arow)', ",") $+ "\n");
    a = a+1;
endo;
call fputs(fh, "MSLABEL," $+ ms.statusLabel $+ "\n");
call fputs(fh, "CDLABEL," $+ cd.statusLabel $+ "\n");
call fputs(fh, "DONE\n");
call close(fh);
print "D5 " $+ d5Mode $+ " m" $+ ftos(d5Model, "%*.*lf", 1, 0) $+ " seed " $+ ftos(d5Seed, "%*.*lf", 1, 0)
    $+ " written, secs " $+ ftos(tFit+tCheap+tMulti, "%*.*lf", 1, 2);
