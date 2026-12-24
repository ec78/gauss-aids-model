/*
** a2_block.template.e -- A2 covariance study: one design, one block (or a
** continuation, or one isolated replication) of replications, one fresh
** tgauss process (protocol dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md
** v2.3, sections 5.1-5.3, 7, 10.2 and 13.1). run_a2.ps1 copies this file to
** jobs/ with the tokens replaced and runs it from this directory. Do not run
** the template itself.
**
** Per replication r (columns: a2_lib.py MAIN_COLS / WB_COLS / TGT_COLS):
**   START,k,r,1      -- the MVP fit (and covariance) starts (watchdog mark)
**   MARK,k,r,3       -- the covariance starts (only when the MVP fit is ok;
**                       not a watchdog mark, it shares the MVP fit's limit)
**   MAIN,...         -- data, MVP fit (_quaidsSymMvpFit, the studied
**                       estimator), covariance (_a2Cov, a2_interfaces.src),
**                       caller-RNG checks, wall times
**   TGT,... x 90     -- estimate, truth, 7 SEs per target (section 7)
**                    -- flushed BEFORE the WB fit starts (10.2)
**   START,k,r,2      -- the WB fit starts (only when the MVP fit is ok)
**   WB,...           -- one full-procedure bootstrap fit (_quaidsDirectSymFit)
**                       from the replication's WB state (5.1-5.2)
**   WBV,k,r,v1..v90  -- the WB replicate's target values
**   ENDREP,k,r
** then DONE (or ISODONE for an isolated job). Numbers %.17g; missing ".".
**
** Status codes: MVP status 0/1 as _quaidsSymMvpFit; 91 = ABORT, 92 = TIMEOUT
** (a reproduced in-fit abort or per-fit timeout, 10.2: the fit is recorded
** ok = 0 without calling it again); WB status 0/1 as _quaidsDirectSymFit,
** 91/92 likewise, 99 = not attempted (the MVP fit has ok = 0, 5.2).
**
** Tokens: __MODE__ __K__ __RFIRST__ __RLAST__ __OUTFILE__
**   __CONT__   1 = continuation after a reproduced ABORT/TIMEOUT (the only
**              mid-block continuation, 10.2); r0 must be a forced replication
**   __ISO__    0 = normal; 1 = isolated rerun of the MVP phase of r0 only;
**              2 = isolated rerun of the WB phase of r0 only (ends ISODONE)
**   __FORCE__  rows [r, phase, code]: phase 1 (MVP) or 2 (WB) of r is
**              recorded as code (91/92) without the fit; {0 0 0} = none
**   __HOOK__   harness test only (smoke block): rows [r, phase, kind]; at that
**              fit (phase 1 MVP, 2 WB, 3 covariance), kind 1 = abort, 2 = hang, 3 = abort that the runner does
**              not pass on to the isolated rerun; {0 0 0} = none
*/
new;
#include a2_includes.inc;

a2Mode = "__MODE__";
a2K = __K__;
a2R0 = __RFIRST__;
a2R1 = __RLAST__;
a2File = "__OUTFILE__";
a2Cont = __CONT__;
a2Iso = __ISO__;
a2Force = __FORCE__;
a2Hook = __HOOK__;

/* stand-in guard, then seed guard, before any data are generated */
_a2GuardImpl(a2Mode);
_a2GuardJob(a2Mode, a2K, a2R0, a2R1, a2Cont, a2Iso, a2Force);
if maxc(abs(vec(a2Hook))) /= 0 and a2Mode $/= "smoke";
    print "A2 SEED GUARD: the test hook is allowed in the smoke block only -- STOP.";
    end;
endif;
if filesa(a2File) $/= "";
    print "A2: " $+ a2File $+ " already exists -- refusing to overwrite. STOP.";
    end;
endif;

struct quaidsControl aCtl;
struct _quaidsSymMvpOut mOut;
struct _quaidsDirectOut dS;

/* section 3.1: the configuration */
aCtl = quaidsControlCreate;
aCtl.linear = 1;
aCtl.homogenous = 1;

mu = _a2Mu(a2K);
cid = _a2ClusterId(a2K);
nClust = 0;
if rows(cid) > 1;
    nClust = maxc(cid);
endif;

fh = fopen(a2File, "w");
if fh == -1;
    print "A2 I/O ERROR: cannot open " $+ a2File $+ " -- STOP.";
    end;
endif;
_a2Put(fh, "HDR", _a2ModeCode(a2Mode)|a2K|a2R0|a2R1|_a2CatalogueId(a2K)|_a2DGPImpl|_a2CovImpl|a2Cont|a2Iso);
call fflush(fh);

r = a2R0;
do while r <= a2R1;
    dataSeed = _a2Seed(a2Mode, 1, a2K, r);
    wbSeed = _a2Seed(a2Mode, 2, a2K, r);
    fMvp = _a2Forced(a2Force, r, 1);
    fWb = _a2Forced(a2Force, r, 2);

    t0 = hsec;
    { w, intcpt, prices, totexp, instr, tp } = _a2Draw(a2K, dataSeed);
    wallData = (hsec-t0)/100;
    tobs = rows(w);
    truth = _a2Targets(tp, mu);

    if a2Iso /= 2;
        _a2Put(fh, "START", a2K|r|1);
        call fflush(fh);
        p1 = _a2RngProbe(20261224);
        rndseed 20261224;
        t0 = hsec;
        if fMvp == 0;
            _a2TestHook(a2Hook, r, 1);
            mOut = _quaidsSymMvpFit(w, intcpt, prices, totexp, instr, aCtl);
            okM = mOut.ok;
            stM = mOut.status;
        else;
            okM = 0;
            stM = fMvp;
        endif;
        wallMvp = (hsec-t0)/100;
        rngMvp = p1 == (rndn(3, 1)|rndu(2, 1));

        /* covariance (P2 through a2_interfaces.src); ok = 0 -> nothing */
        rndseed 20261224;
        t0 = hsec;
        if okM == 1;
            /* covariance mark (review P3 nit 18): an abort after this line and
               before MAIN is in the covariance, not the MVP fit. Not a START
               mark: the covariance shares the MVP fit's 1800 s (10.2). */
            _a2Put(fh, "MARK", a2K|r|3);
            call fflush(fh);
            _a2TestHook(a2Hook, r, 3);
            { avHC, avCR, se } = _a2Cov(mOut, w, intcpt, prices, totexp, instr, aCtl, cid, mu);
            est = _a2Targets(mOut.bFull, mu);
            pfErr = _a2PfErr(mOut.bFull, tp);
            mfld = mOut.selStart|mOut.nEligible|mOut.crit|mOut.marginOtherBasin|mOut.nearTie
                |mOut.iterations|mOut.hOk|mOut.hCrit;
        else;
            avHC = 0;
            avCR = 0;
            se = _a2Missing(90, 7);
            est = _a2Missing(90, 1);
            pfErr = miss(0, 0);
            if fMvp == 0;
                mfld = mOut.selStart|mOut.nEligible|mOut.crit|mOut.marginOtherBasin|mOut.nearTie
                    |mOut.iterations|mOut.hOk|mOut.hCrit;
            else;
                mfld = _a2Missing(8, 1);
            endif;
        endif;
        if nClust > 0;
            avBind = avCR;
        else;
            avBind = avHC;
            avCR = miss(0, 0);
        endif;
        wallCov = (hsec-t0)/100;
        rngCov = p1 == (rndn(3, 1)|rndu(2, 1));

        mainRow = a2K|r|_a2ModeCode(a2Mode)|dataSeed|wbSeed|_a2CatalogueId(a2K)|_a2DGPImpl|_a2CovImpl
            |tobs|nClust|mu|okM|stM|mfld|pfErr|avHC|avCR|avBind|rngMvp|rngCov|(fMvp /= 0)
            |wallData|wallMvp|wallCov;
        _a2Put(fh, "MAIN", mainRow);
        j = 1;
        do while j <= 90;
            _a2Put(fh, "TGT", a2K|r|j|est[j]|truth[j]|se[j, .]');
            j = j+1;
        endo;
        call fflush(fh);
        if a2Iso == 1;
            break;
        endif;
    else;
        okM = 1;      /* isolated WB phase: the MVP phase of r was ok */
    endif;

    /* WB (5.1-5.2): one full-procedure bootstrap fit, only if the MVP fit is ok */
    wallWb = 0;
    rngWb = 1;
    if okM /= 1;
        wbOk = miss(0, 0);
        wbSt = 99;
        wb = _a2Missing(90, 1);
        wbPfErr = miss(0, 0);
        nIdx = 0;
    else;
        { idx, st } = _a2ResampleIdx(tobs, cid, wbSeed);
        nIdx = rows(idx);
        _a2Put(fh, "START", a2K|r|2);
        call fflush(fh);
        p1 = _a2RngProbe(20261224);
        rndseed 20261224;
        t0 = hsec;
        if fWb == 0;
            _a2TestHook(a2Hook, r, 2);
            dS = _quaidsDirectSymFit(w[idx, .], intcpt[idx, .], prices[idx, .], totexp[idx, .], instr[idx, .], aCtl);
            wbOk = dS.ok;
            wbSt = dS.status;
        else;
            wbOk = 0;
            wbSt = fWb;
        endif;
        wallWb = (hsec-t0)/100;
        rngWb = p1 == (rndn(3, 1)|rndu(2, 1));
        if wbOk == 1;
            wb = _a2Targets(dS.bFull, mu);
            wbPfErr = _a2PfErr(dS.bFull, tp);
        else;
            wb = _a2Missing(90, 1);
            wbPfErr = miss(0, 0);
        endif;
    endif;
    _a2Put(fh, "WB", a2K|r|wbOk|wbSt|wbPfErr|nIdx|rngWb|(fWb /= 0)|wallWb);
    _a2Put(fh, "WBV", a2K|r|wb);
    if a2Iso == 2;
        break;
    endif;
    _a2Put(fh, "ENDREP", a2K|r);
    call fflush(fh);
    print "A2 " $+ a2Mode $+ " k " $+ ftos(a2K, "%*.*lf", 1, 0) $+ " r " $+ ftos(r, "%*.*lf", 1, 0)
        $+ " ok " $+ ftos(okM, "%*.*lf", 1, 0) $+ " secs " $+ ftos(wallMvp+wallCov+wallWb, "%*.*lf", 1, 2);
    r = r+1;
endo;
if a2Iso;
    call fputs(fh, "ISODONE\n");
else;
    call fputs(fh, "DONE\n");
endif;
call close(fh);
