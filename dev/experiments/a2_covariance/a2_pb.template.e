/*
** a2_pb.template.e -- A2 covariance study: the per-replication bootstrap
** (PB, protocol dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md v2.3,
** sections 5.2-5.3, 6.3 and 10.2) of one replication, one fresh tgauss
** process. run_a2.ps1 -Part pb copies this file to jobs/ with the tokens
** replaced. The runner starts it only when the replication's original fit
** has ok = 1 (otherwise it records a PB miss without a job, 5.2).
**
** Regenerates replication r of design k from its data seed, then draws B
** resamples from ONE state (the PB seed), threaded through the B resamples
** in order, and refits each with the whole S procedure (_quaidsDirectSymFit).
** B = 199 except in the smoke block (harness test). A replicate with ok = 0
** is recorded with its status and never redrawn.
**
** Every resample is drawn in order from the PB seed, also for a forced or
** skipped replicate, so replicate b always gets the identical resample: an
** isolated rerun (__ISO__ = b) replays the stream through b and fits only b;
** a continuation (__BFIRST__ = b > 1, b forced) replays 1..b-1 without
** fitting (10.2).
**
** Output (refuses to overwrite) __OUTFILE__ (a2_lib.py PB_HDR_COLS, PB_COLS):
**   HDR,<modeCode,k,r,B,pbSeed,catalogueId,dgpImpl,b0,iso>
**   per b: START,k,r,b   then   PB,<k,r,b,ok,status,pfErr,nRows,forced,rngPb,wallPb, 90 values>
**          (rngPb: the caller's rndseed state unchanged by this replicate's
**          fit, checked per replicate so that every process of a continued
**          job is covered after the merge; 10.2 I1)
**   RNG,<1 iff every replicate fitted in this process had rngPb = 1>
**   DONE (ISODONE for an isolated job)
** Status: as _quaidsDirectSymFit, 91 ABORT / 92 TIMEOUT for a reproduced
** abort or per-fit timeout (recorded without calling the fit).
*/
new;
#include a2_includes.inc;

a2Mode = "__MODE__";
a2K = __K__;
a2R = __R__;
a2B = __B__;
a2B0 = __BFIRST__;
a2Iso = __ISO__;
a2Force = __FORCE__;
a2Hook = __HOOK__;
a2File = "__OUTFILE__";

_a2GuardImpl(a2Mode);
_a2GuardPB(a2Mode, a2K, a2R, a2B, a2B0, a2Iso, a2Force);
if maxc(abs(vec(a2Hook))) /= 0 and a2Mode $/= "smoke";
    print "A2 SEED GUARD: the test hook is allowed in the smoke block only -- STOP.";
    end;
endif;
if filesa(a2File) $/= "";
    print "A2: " $+ a2File $+ " already exists -- refusing to overwrite. STOP.";
    end;
endif;

struct quaidsControl aCtl;
struct _quaidsDirectOut dS;
aCtl = quaidsControlCreate;
aCtl.linear = 1;
aCtl.homogenous = 1;

mu = _a2Mu(a2K);
cid = _a2ClusterId(a2K);
dataSeed = _a2Seed(a2Mode, 1, a2K, a2R);
pbSeed = _a2Seed(a2Mode, 3, a2K, a2R);
{ w, intcpt, prices, totexp, instr, tp } = _a2Draw(a2K, dataSeed);
tobs = rows(w);

fh = fopen(a2File, "w");
if fh == -1;
    print "A2 I/O ERROR: cannot open " $+ a2File $+ " -- STOP.";
    end;
endif;
_a2Put(fh, "HDR", _a2ModeCode(a2Mode)|a2K|a2R|a2B|pbSeed|_a2CatalogueId(a2K)|_a2DGPImpl|a2B0|a2Iso);
call fflush(fh);

bLast = a2B;
if a2Iso;
    bLast = a2Iso;
endif;
rngAll = 1;
st = pbSeed;
b = 1;
do while b <= bLast;
    { idx, st } = _a2ResampleIdx(tobs, cid, st);
    if b < a2B0 or (a2Iso and b < a2Iso);
        b = b+1;
        continue;     /* replay only: this replicate is not refitted here */
    endif;
    _a2Put(fh, "START", a2K|a2R|b);
    call fflush(fh);
    fc = _a2Forced(a2Force, b, 1);
    p1 = _a2RngProbe(20261225);
    rndseed 20261225;
    t0 = hsec;
    if fc == 0;
        _a2TestHook(a2Hook, b, 1);
        dS = _quaidsDirectSymFit(w[idx, .], intcpt[idx, .], prices[idx, .], totexp[idx, .], instr[idx, .], aCtl);
        okB = dS.ok;
        stB = dS.status;
    else;
        okB = 0;
        stB = fc;
    endif;
    wallPb = (hsec-t0)/100;
    rngB = p1 == (rndn(3, 1)|rndu(2, 1));
    rngAll = rngAll and rngB;
    if okB == 1;
        v = _a2Targets(dS.bFull, mu);
        pf = _a2PfErr(dS.bFull, tp);
    else;
        v = _a2Missing(90, 1);
        pf = miss(0, 0);
    endif;
    _a2Put(fh, "PB", a2K|a2R|b|okB|stB|pf|rows(idx)|(fc /= 0)|rngB|wallPb|v);
    call fflush(fh);
    b = b+1;
endo;
_a2Put(fh, "RNG", rngAll);
if a2Iso;
    call fputs(fh, "ISODONE\n");
else;
    call fputs(fh, "DONE\n");
endif;
call close(fh);
print "A2 PB " $+ a2Mode $+ " k " $+ ftos(a2K, "%*.*lf", 1, 0) $+ " r " $+ ftos(a2R, "%*.*lf", 1, 0) $+ " done";
