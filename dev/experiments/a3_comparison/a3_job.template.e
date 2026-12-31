/*
** a3_job.template.e -- A3 descriptive comparison: one cell c, replications
** r0..r1, one fresh tgauss process. run_a3.ps1 copies this file to jobs/
** with the tokens replaced and runs it from this directory (working
** directory dev/experiments/a3_comparison). Do not run the template itself.
**
** Per replication (columns: a3_analyze.py REP_COLS):
**   START,c,r            -- the replication starts (resume / abort mark)
**   REP,...              -- outcomes, criteria, differences, wall times
**   COEF,c,r,arm,vec(b)  -- full (ng+1) x n coefficients, arms 1..7
**   ENDREP,c,r
** then DONE. Numbers %.17g; missing ".".
**
** Arms (all on the same data):
**   1 MS  _quaidsSymMvpFit() symmetric estimate        mOut.bFull
**   2 MH  its homogeneity-only H endpoint              mOut.hBFull
**   3 QS  shipped quaidsFit(), defaults, symmetric     qOut.bS
**   4 QH  shipped quaidsFit(), defaults, homogeneity   qOut.b
**   5 LS  quaidsFit(), maxiter 1000, err 1e-10, sym.   lOut.bS
**   6 LH  quaidsFit(), maxiter 1000, err 1e-10, homog. lOut.b
**   7 truth (catalogue trueParams; D18: IV pseudo-true)
** Tokens: __C__ __RFIRST__ __RLAST__ __OUTFILE__
*/
new;
#include a3_includes.inc;

a3C = __C__;
a3R0 = __RFIRST__;
a3R1 = __RLAST__;
a3File = "__OUTFILE__";

/* seed guard for the whole job before any data are generated */
call _a3Seed(a3C, a3R0);
call _a3Seed(a3C, a3R1);
if a3R1 < a3R0;
    print "A3 SEED GUARD: r1 < r0 -- STOP.";
    end;
endif;
if filesa(a3File) $/= "";
    print "A3: " $+ a3File $+ " already exists -- refusing to overwrite. STOP.";
    end;
endif;

struct quaidsControl aCtl;
struct quaidsControl lCtl;
struct _quaidsSymMvpOut mOut;
struct quaidsOut qOut;
struct quaidsOut lOut;

/* the MVP's scope: iterated AIDS, homogeneity + symmetry, unweighted */
aCtl = quaidsControlCreate;
aCtl.linear = 1;
aCtl.homogenous = 1;
/* shipped long-iteration variant: only maxiter and err differ */
lCtl = aCtl;
lCtl.maxiter = 1000;
lCtl.err = 1e-10;

spec = _a3Spec(a3C);

fh = fopen(a3File, "w");
if fh == -1;
    print "A3 I/O ERROR: cannot open " $+ a3File $+ " -- STOP.";
    end;
endif;
_a3Put(fh, "HDR", a3C|a3R0|a3R1|_a3CatalogueId(a3C)|spec[1]|spec[2]|aCtl.maxiter|aCtl.err|lCtl.maxiter|lCtl.err);
call fflush(fh);

r = a3R0;
do while r <= a3R1;
    seed = _a3Seed(a3C, r);
    _a3Put(fh, "START", a3C|r);
    call fflush(fh);

    { w, intcpt, prices, totexp, instr, tp } = _quaidsDGPGenerate(spec, seed);
    tr = _a3Truth(a3C, tp);
    n = cols(w);

    /* shipped, defaults */
    t0 = hsec;
    qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
    wallQ = (hsec-t0)/100;
    /* shipped, long iteration */
    t0 = hsec;
    lOut = quaidsFit(w, intcpt, prices, totexp, instr, lCtl);
    wallL = (hsec-t0)/100;
    /* MVP */
    t0 = hsec;
    mOut = _quaidsSymMvpFit(w, intcpt, prices, totexp, instr, aCtl);
    wallM = (hsec-t0)/100;

    nif = cols(qOut.intcptFull);
    rr = nif + n + 2;
    /* the MVP's first stage is quaidsFit(maxiter = 1): same u and intercepts */
    uSame = (rows(mOut.u) == rows(qOut.u)) and (mOut.u == qOut.u) and (mOut.intcptFull == qOut.intcptFull);
    uMax = maxc(abs(mOut.u - qOut.u));

    if mOut.ok == 1;
        bMS = mOut.bFull;
    else;
        bMS = miss(zeros(rr, n), 0);
    endif;
    if mOut.hOk == 1;
        bMH = mOut.hBFull;
    else;
        bMH = miss(zeros(rr, n), 0);
    endif;
    bQS = qOut.bS;
    bQH = qOut.b;
    bLS = lOut.bS;
    bLH = lOut.b;

    a0 = aCtl.alpha0;
    critMS = _a3Crit(bMS, w, mOut.intcptFull, prices, totexp, mOut.u, a0);
    critMH = _a3Crit(bMH, w, mOut.intcptFull, prices, totexp, mOut.u, a0);
    critQS = _a3Crit(bQS, w, qOut.intcptFull, prices, totexp, qOut.u, a0);
    critQH = _a3Crit(bQH, w, qOut.intcptFull, prices, totexp, qOut.u, a0);
    critLS = _a3Crit(bLS, w, lOut.intcptFull, prices, totexp, lOut.u, a0);
    critLH = _a3Crit(bLH, w, lOut.intcptFull, prices, totexp, lOut.u, a0);

    /* stationarity of the exact criterion at every arm (step 1e-5) */
    { gMS, rtMS } = _a3Grad(bMS, 1, 1e-5, w, mOut.intcptFull, prices, totexp, mOut.u, a0);
    { gQS, rtQS } = _a3Grad(bQS, 1, 1e-5, w, qOut.intcptFull, prices, totexp, qOut.u, a0);
    { gLS, rtLS } = _a3Grad(bLS, 1, 1e-5, w, lOut.intcptFull, prices, totexp, lOut.u, a0);
    { gMH, rtMH } = _a3Grad(bMH, 0, 1e-5, w, mOut.intcptFull, prices, totexp, mOut.u, a0);
    { gQH, rtQH } = _a3Grad(bQH, 0, 1e-5, w, qOut.intcptFull, prices, totexp, qOut.u, a0);
    { gLH, rtLH } = _a3Grad(bLH, 0, 1e-5, w, lOut.intcptFull, prices, totexp, lOut.u, a0);
    rtMax = maxc(missrv(rtMS|rtQS|rtLS|rtMH|rtQH|rtLH, 0));

    if mOut.ok == 1;
        mfld = mOut.selStart|mOut.nEligible|mOut.iterations|mOut.gnorm|mOut.marginOtherBasin|mOut.nearTie|mOut.exactTies|mOut.crit;
    else;
        mfld = miss(zeros(8, 1), 0);
        mfld[2] = mOut.nEligible;
    endif;
    if mOut.hOk == 1;
        hfld = mOut.hSelStart|mOut.hNEligible|mOut.hIterations|mOut.hGnorm|mOut.hMarginOtherBasin|mOut.hNearTie|mOut.hCrit;
    else;
        hfld = miss(zeros(7, 1), 0);
        hfld[2] = mOut.hNEligible;
    endif;

    row = a3C|r|seed|_a3CatalogueId(a3C)|rows(w)|n|cols(instr)
        |qOut.converged|qOut.iterations|qOut.finalErr|qOut.homogCrit|qOut.symcCrit|qOut.symValid|wallQ
        |lOut.converged|lOut.iterations|lOut.finalErr|wallL
        |mOut.ok|mOut.status|mfld|mOut.hOk|mOut.hStatus|hfld|wallM
        |uSame|uMax
        |critMS|critMH|critQS|critQH|critLS|critLH
        |_a3BlockDiff(bMS, bQS, nif, n)|_a3BlockDiff(bMH, bQH, nif, n)
        |_a3BlockDiff(bMS, bLS, nif, n)|_a3BlockDiff(bMH, bLH, nif, n)
        |_a3BlockDiff(bQS, bLS, nif, n)
        |_a3PfErr(bMS, tr)|_a3PfErr(bMH, tr)|_a3PfErr(bQS, tr)|_a3PfErr(bQH, tr)|_a3PfErr(bLS, tr)|_a3PfErr(bLH, tr)
        |_a3Asym(bMS, nif, n)|_a3Asym(bQS, nif, n)|_a3Asym(bLS, nif, n)
        |gMS|gQS|gLS|gMH|gQH|gLH|rtMax;
    _a3Put(fh, "REP", row);
    _a3Put(fh, "COEF", a3C|r|1|vec(bMS));
    _a3Put(fh, "COEF", a3C|r|2|vec(bMH));
    _a3Put(fh, "COEF", a3C|r|3|vec(bQS));
    _a3Put(fh, "COEF", a3C|r|4|vec(bQH));
    _a3Put(fh, "COEF", a3C|r|5|vec(bLS));
    _a3Put(fh, "COEF", a3C|r|6|vec(bLH));
    _a3Put(fh, "COEF", a3C|r|7|vec(tr));
    _a3Put(fh, "ENDREP", a3C|r);
    call fflush(fh);
    print "A3 c " $+ ftos(a3C, "%*.*lf", 1, 0) $+ " r " $+ ftos(r, "%*.*lf", 1, 0)
        $+ " mvpOk " $+ ftos(mOut.ok, "%*.*lf", 1, 0) $+ " shipConv " $+ ftos(qOut.converged, "%*.*lf", 1, 0)
        $+ " secs " $+ ftos(wallQ+wallL+wallM, "%*.*lf", 1, 2);
    r = r+1;
endo;
call fputs(fh, "DONE\n");
call close(fh);
