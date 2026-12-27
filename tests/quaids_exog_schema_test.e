/*
** quaids_exog_schema_test.e
**
** Stage O13 (owner decision O13, dev/experiments/dc2_exogenous/README.md
** section 5 item 6): schema and field-default checks for the exogenous-
** expenditure mode, against docs/command-reference/quaidsFit.md (returned
** fields in both modes), quaidsControlCreate.md (exogenous default 0, the
** private _exogInner), quaidsSetExpenditureMode.md, quaids.md (legacy
** wrapper), quaidsEndogeneityFit.md (quaidsEndogOut) and quaidsWeakIVFit.md
** (quaidsWeakIVOut).
**
** Shapes are checked for LA-AIDS, iterated AIDS and QUAIDS x homogenous 0/1
** against the IV fit on the same data: an exogenous fit has nu = 0 and one
** coefficient row fewer (the u row) in homogB, b, bS, bestB, with their
** covariances shrunk accordingly. Convergence of the iterated fits is not
** asserted (Experimental tier; dev/experiments/dc2_exogenous/README.md
** section 5 item 3); a field-consistency rule is asserted instead.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_exog_schema_test.e
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src
#include ../src/quaidsrobust.src
#include ../src/quaidsendog.src
#include quaidsfixtures.src

nfail = 0;
ncheck = 0;

proc (0) = check(cond, label);
    local i;
    i = ncheck + 1;
    ncheck = i;
    if cond;
        print "PASS  " $+ label;
    else;
        print "FAIL  " $+ label;
        nfail = nfail + 1;
    endif;
endp;

proc (1) = maxAbs(a, b);
    retp(maxc(maxc(abs(a - b))));
endp;

proc (1) = countInFile(fname, needle);
    local s, k, c;
    s = getf(fname, 0);
    c = 0;
    k = strindx(s, needle, 1);
    do while k > 0;
        c = c + 1;
        k = strindx(s, needle, k + 1);
    endo;
    retp(c);
endp;

warnTxt = "WARNING: log total expenditure treated as EXOGENOUS";

/* ---------------- control defaults ---------------- */
aCtl = quaidsControlCreate();
call check(aCtl.exogenous == 0 and aCtl._exogInner == 0 and quaidsGetExpenditureMode(aCtl) $== "iv",
    "quaidsControlCreate: exogenous = 0 (IV default), private _exogInner = 0");
aCtlE = quaidsSetExpenditureMode(aCtl, "Exogenous");
call check(aCtlE.exogenous == 1 and aCtlE._exogInner == 0 and aCtl.exogenous == 0,
    "quaidsSetExpenditureMode returns a copy with exogenous = 1 (case-insensitive), _exogInner untouched");

{ w, intcpt, prices, totexp, instr, trueP } = _quaidsSyntheticDGP(400, 52, 0, 0);
n = cols(w);
tobs = rows(w);

/* ---------------- IV mode: silent, new fields at their IV defaults ---------------- */
aCtl.linear = 1; aCtl.maxiter = 1; aCtl.homogenous = 1;
output file = exog_schema_probe1.txt reset;
print "BEGIN-SILENT";
qIV = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
print "END-SILENT";
output off;
s = getf("exog_schema_probe1.txt", 0);
call deleteFile("exog_schema_probe1.txt");
call check(strindx(s, "END-SILENT", 1) - strindx(s, "BEGIN-SILENT", 1) < 20 and strindx(s, "WARNING", 1) == 0,
    "IV mode: quaidsFit prints nothing");
call check(qIV.exogenous == 0 and qIV.nu == 1 and qIV.endogTestValid == 0 and scalmiss(qIV.endogTestStat)
    and scalmiss(qIV.endogTestPval) and scalmiss(qIV.endogTestDf) and qIV.endogTestReason $== ""
    and scalmiss(qIV.ivPartialF) and scalmiss(qIV.ivPartialFPval) and scalmiss(qIV.ivPartialRsq),
    "IV mode: exogenous = 0, nu = 1; endogTest*/ivPartial* left missing, endogTestValid = 0, endogTestReason = \"\"");

/* ---------------- exogenous: shapes for every model x homogenous ---------------- */
struct quaidsControl c;
model = 1;
do while model <= 3;
    hom = 0;
    do while hom <= 1;
        c = quaidsControlCreate();
        c.linear = model < 3;
        c.maxiter = 200;
        c.err = 1e-6;
        if model == 1;
            c.maxiter = 1;
        endif;
        c.homogenous = hom;
        qI = quaidsFit(w, intcpt, prices, totexp, instr, c);
        c = quaidsSetExpenditureMode(c, "exogenous");
        qE = quaidsFit(w, intcpt, prices, totexp, instr, c);
        lbl = qE.model $+ ftos(hom, " homogenous=%*.*lf", 1, 0);
        call check(qE.model $== qI.model and qE.exogenous == 1 and qE.nu == 0 and qE.ng == qI.ng - 1
            and rows(qE.homogB) == qE.ng and cols(qE.homogB) == n,
            "exogenous " $+ lbl $+ ": exogenous = 1, nu = 0, ng = IV ng - 1, homogB ng x n");
        /* homogenous = 0 has no symmetry stage: bS/vS are the scalar 0
           placeholder in both modes */
        if hom;
            okS = rows(qE.bS) == rows(qI.bS) - 1;
        else;
            okS = rows(qE.bS)*cols(qE.bS) == 1 and qE.bS == 0 and rows(qI.bS)*cols(qI.bS) == 1;
        endif;
        call check(rows(qE.b) == rows(qI.b) - 1 and okS and rows(qE.bestB) == rows(qI.bestB) - 1
            and cols(qE.b) == n and cols(qE.bestB) == n,
            "exogenous " $+ lbl $+ ": b, bestB (and bS when homogenous) have one row fewer than the IV fit (no u row)");
        call check(rows(qE.bestV) == n*rows(qE.bestB) and rows(qE.v)*rows(qI.b) == rows(qI.v)*rows(qE.b)
            and rows(qE.vS)*rows(qI.bS) == rows(qI.vS)*rows(qE.bS),
            "exogenous " $+ lbl $+ ": bestV, v, vS shrink with their coefficient matrices");
        call check(qE.overidValid == 0 and qE.ninst == 1 and rows(qE.u) == tobs and cols(qE.u) == 1
            and rows(qE.ivB) == qE.nz and qE.endogTestDf == n - 1,
            "exogenous " $+ lbl $+ ": overidValid = 0; u (T x 1) and first stage filled; endogTestDf = n - 1");
        /* LA-AIDS has no iteration, so its auxiliary IV fit always
           "converges": the test must be available. The iterated models are
           Experimental: valid, or unavailable with a documented reason. */
        okValid = qE.endogTestValid == 1 and qE.endogTestReason $== "" and qE.endogTestPval >= 0 and qE.endogTestPval <= 1;
        if model == 1;
            call check(okValid, "exogenous " $+ lbl $+ ": endogeneity test computed (endogTestValid = 1, reason \"\")");
        else;
            call check(okValid
                or (qE.endogTestValid == 0 and scalmiss(qE.endogTestStat) and (qE.endogTestReason $== "auxiliary IV fit did not converge"
                    or qE.endogTestReason $== "u-block covariance not positive definite")),
                "exogenous " $+ lbl $+ ": endogTestValid = 1 with reason \"\", or 0 with a documented reason and missing statistic");
        endif;
        call check(qE.ivPartialF > 0 and qE.ivPartialFPval >= 0 and qE.ivPartialFPval <= 1 and qE.ivPartialRsq > 0 and qE.ivPartialRsq < 1,
            "exogenous " $+ lbl $+ ": ivPartialF, ivPartialFPval, ivPartialRsq filled");
        hom = hom + 1;
    endo;
    model = model + 1;
endo;

/* ---------------- exogenous LA-AIDS: field values ---------------- */
aCtlE.linear = 1; aCtlE.maxiter = 1; aCtlE.homogenous = 1;
output file = exog_schema_probe2.txt reset;
print "BEGIN-FIT";
qE = quaidsFit(w, intcpt, prices, totexp, instr, aCtlE);
print "END-FIT";
output off;
nw = countInFile("exog_schema_probe2.txt", "WARNING");
nw1 = countInFile("exog_schema_probe2.txt", warnTxt);
call deleteFile("exog_schema_probe2.txt");
call check(nw == 1 and nw1 == 1, "exogenous quaidsFit prints exactly one line of warning and nothing else flagged WARNING");
wk = quaidsWeakIVFit(intcpt, prices, totexp, instr);
call check(abs(qE.ivPartialF - wk.partialF) < 1e-12*wk.partialF and abs(qE.ivPartialFPval - wk.partialFPval) < 1e-12
    and abs(qE.ivPartialRsq - wk.partialRsq) < 1e-12,
    "exogenous fit: ivPartialF, ivPartialFPval, ivPartialRsq equal quaidsWeakIVFit's classical first-stage numbers");
call check(qE.weighted == 0 and qE.nobs == tobs and qE.n == n and qE.n1 == n - 1 and qE.symValid == 1,
    "exogenous fit: nobs, n, n1, weighted, symValid as for an IV fit");

qE0 = quaidsFit(w, intcpt, prices, totexp, 0, aCtlE);
call check(qE0.ninst == 0 and qE0.nu == 0 and qE0.endogTestValid == 0 and qE0.endogTestReason $== "no instruments"
    and qE0.endogTestDf == n - 1 and scalmiss(qE0.endogTestStat) and scalmiss(qE0.endogTestPval)
    and scalmiss(qE0.ivPartialF) and scalmiss(qE0.ivPartialFPval) and scalmiss(qE0.ivPartialRsq) and qE0.overidValid == 0,
    "exogenous fit, instr = 0: ninst = 0, reason \"no instruments\", statistics and partial-F fields missing");

/* the private _exogInner: never set by hand; documented effect checked */
struct quaidsControl hand;
hand = aCtlE;
hand._exogInner = 1;
output file = exog_schema_probe3.txt reset;
qH = quaidsFit(w, intcpt, prices, totexp, instr, hand);
output off;
nwH = countInFile("exog_schema_probe3.txt", "WARNING");
call deleteFile("exog_schema_probe3.txt");
call check(nwH == 0 and qH.endogTestValid == 0 and scalmiss(qH.endogTestStat)
    and qH.endogTestReason $== "not computed for an internal refit" and maxAbs(qH.bestB, qE.bestB) == 0,
    "_exogInner = 1 (private): no warning, no test, endogTestReason \"not computed for an internal refit\", same estimates");

/* _exogInner = 1 with instr = 0: "no instruments" takes precedence (the
   internal-refit reason applies only when instruments are given) */
output file = exog_schema_probe5.txt reset;
qH0 = quaidsFit(w, intcpt, prices, totexp, 0, hand);
output off;
nwH0 = countInFile("exog_schema_probe5.txt", "WARNING");
call deleteFile("exog_schema_probe5.txt");
call check(nwH0 == 0 and qH0.endogTestValid == 0 and qH0.endogTestReason $== "no instruments" and scalmiss(qH0.ivPartialF)
    and maxAbs(qH0.bestB, qE.bestB) == 0,
    "_exogInner = 1 with instr = 0: no warning, endogTestReason \"no instruments\", same estimates");

/* auxiliary IV fit not converged (iterated AIDS stopped at maxiter = 2) */
aCtlE2 = quaidsControlCreate();
aCtlE2 = quaidsSetExpenditureMode(aCtlE2, "exogenous");
aCtlE2.linear = 1; aCtlE2.maxiter = 2; aCtlE2.err = 1e-14; aCtlE2.homogenous = 1;
qN = quaidsFit(w, intcpt, prices, totexp, instr, aCtlE2);
call check(qN.endogTestValid == 0 and qN.endogTestReason $== "auxiliary IV fit did not converge" and scalmiss(qN.endogTestStat),
    "exogenous iterated fit at maxiter = 2: endogTestReason \"auxiliary IV fit did not converge\", statistic missing");

/* ---------------- legacy quaids() wrapper in exogenous mode ---------------- */
output file = exog_schema_probe4.txt reset;
{ b1, v1, b2, v2 } = quaids(w, intcpt, prices, totexp, instr, aCtlE);
output off;
nwL = countInFile("exog_schema_probe4.txt", warnTxt);
nbL = countInFile("exog_schema_probe4.txt", "WARNING: EXOGENOUS-EXPENDITURE FIT");
niL = countInFile("exog_schema_probe4.txt", "INSTRUMENTAL REGRESSION");
call deleteFile("exog_schema_probe4.txt");
call check(maxAbs(b1, qE.b) == 0 and maxAbs(v1, qE.v) == 0 and maxAbs(b2, qE.bS) == 0 and maxAbs(v2, qE.vS) == 0,
    "legacy quaids() in exogenous mode returns quaidsFit's b, v, bS, vS exactly");
call check(nwL == 1 and nbL == 1 and niL == 0,
    "legacy quaids() in exogenous mode prints the warning and the printQuaids banner (no first-stage block)");

/* ---------------- quaidsEndogOut ---------------- */
eE = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aCtlE);
call check(eE.mode $== "exogenous" and eE.model $== "LA-AIDS" and eE.n == n and eE.df == n - 1 and eE.testValid == 1
    and eE.testReason $== "" and rows(eE.uCoef) == n - 1 and rows(eE.uSE) == n - 1 and eE.ivConverged == 1,
    "quaidsEndogOut (exogenous): mode, model, n, df = n - 1, uCoef/uSE (n-1) x 1, ivConverged");
call check(eE.stat == qE.endogTestStat and eE.pval == qE.endogTestPval and eE.df == qE.endogTestDf,
    "quaidsEndogeneityFit (exogenous): numbers equal the endogTest* fields of a top-level exogenous quaidsFit");
call check(eE.robustValid == 0 and eE.robustType $== "HC1" and scalmiss(eE.robustStat) and scalmiss(eE.robustPval)
    and eE.robustReason $== _quaidsEndogRobustWithheld(),
    "quaidsEndogOut: robust Wald not reported (robustValid = 0, missing), robustType HC1, reason set");
call check(eE.weakValid == 1 and eE.weakNinst == 1 and eE.weakPartialF == wk.partialF and eE.weakRobustF == wk.robustF
    and eE.weakPartialFDf1 == wk.partialFDf1 and eE.weakPartialFDf2 == wk.partialFDf2 and eE.weakRobustType $== "HC1"
    and eE.weakPrimaryStat $== "classical" and rows(eE.weakSyCritSize) == 4 and eE.weakWeak10Size == wk.weak10Size,
    "quaidsEndogOut weak* fields are the quaidsWeakIVFit fields");
eC = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aCtlE, ceil(seqa(1, 1, tobs)/10));
call check(eC.robustType $== "CR1" and eC.weakRobustType $== "CR1" and eC.robustValid == 0,
    "quaidsEndogOut with clusterId: robustType and weakRobustType CR1; robust Wald still not reported");

/* ---------------- quaidsWeakIVOut ---------------- */
call check(wk.nobs == tobs and wk.ninst == 1 and wk.nincluded == 1 + cols(intcpt) + n and wk.weighted == 0
    and wk.clustered == 0 and wk.nClusters == tobs and rows(wk.pi2) == 1,
    "quaidsWeakIVOut: nobs, ninst, nincluded = 1 + K + N, weighted/clustered flags, nClusters = nobs, pi2 L x 1");
call check(wk.partialFDf1 == 1 and wk.partialFDf2 == tobs - (1 + cols(intcpt) + n + 1) and wk.robustType $== "HC1"
    and wk.robustFDf2 == wk.partialFDf2 and rows(wk.syCritSize) == 4 and rows(wk.syCritBias) == 4
    and scalmiss(wk.syCritBias[1]) and wk.primaryStat $== "classical",
    "quaidsWeakIVOut: F(L, T-k) dfs, HC1 robust F df, Stock-Yogo 4 x 1 (bias missing for L < 3), primary classical");

print;
print "-----------------------------------------------------------";
if nfail == 0;
    print ftos(ncheck, "EXOGENOUS SCHEMA TEST: ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print ftos(nfail, "EXOGENOUS SCHEMA TEST: %*.*lf CHECKS FAILED", 1, 0);;
    print ftos(ncheck, " (of %*.*lf total)", 1, 0);
endif;
print "-----------------------------------------------------------";
