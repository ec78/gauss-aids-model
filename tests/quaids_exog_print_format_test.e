/*
** quaids_exog_print_format_test.e
**
** Stage O13 (owner decision O13, dev/experiments/dc2_exogenous/README.md
** section 5 item 6): printed output of the exogenous-expenditure mode,
** against the public docs: the quaidsFit warning
** (quaidsSetExpenditureMode.md: always printed, test result or "untested"),
** the printQuaids banner (printQuaids.md: starts with a warning banner,
** then the endogeneity test, unavailable with the reason, or untested, and
** the first-stage partial F; IV output unchanged), the legacy wrapper
** (quaids.md), printQuaidsEndogeneity.md and printQuaidsWeakIV.md.
**
** Technique as in tests/quaids_print_format_test.e: write real output to a
** file with `output file`, read it back, check the text. Printed numbers
** are parsed back and compared with the stored values at the printed
** precision (not rebuilt with the package's own formatter). The byte-for-
** byte IV-mode printQuaids golden is tests/quaids_iv_regression_golden_test.e
** (G0); here IV output is only checked to carry no exogenous text.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_exog_print_format_test.e
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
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

proc (1) = has(s, needle);
    retp(strindx(s, needle, 1) > 0);
endp;

/* the number printed right after the first occurrence of tag: the longest
   run of characters from "0123456789.-" there, without a trailing "."
   (a sentence end); missing if tag is absent. */
proc (1) = numAfter(s, tag);
    local k, t, i, c, num;
    k = strindx(s, tag, 1);
    if k == 0;
        retp(miss(0, 0));
    endif;
    t = strsect(s, k + strlen(tag), 40);
    num = "";
    i = 1;
    do while i <= strlen(t);
        c = strsect(t, i, 1);
        if strindx("0123456789.-", c, 1) == 0;
            break;
        endif;
        num = num $+ c;
        i = i + 1;
    endo;
    if strlen(num) > 0;
        if strsect(num, strlen(num), 1) $== ".";
            num = strsect(num, 1, strlen(num) - 1);
        endif;
    endif;
    if strlen(num) == 0;
        retp(miss(0, 0));
    endif;
    retp(stof(num));
endp;

/* the text printed right after the first occurrence of tag (next n chars) */
proc (1) = textAfter(s, tag, nch);
    local k;
    k = strindx(s, tag, 1);
    if k == 0;
        retp("");
    endif;
    retp(strsect(s, k + strlen(tag), nch));
endp;

/* a marker value printed before ("MARKA:") and after ("MARKB:") a printer
   renders identically: the printer left GAUSS's global print format as it
   found it */
proc (1) = sameMarker(s);
    local a, b;
    a = textAfter(s, "MARKA:", 18);
    b = textAfter(s, "MARKB:", 18);
    retp(strlen(a) > 0 and a $== b);
endp;

/* capture helper file names */
f1 = "exog_print_probe1.txt";

banner = "WARNING: EXOGENOUS-EXPENDITURE FIT -- log total expenditure treated as exogenous (no control function).";
warnTest = "WARNING: log total expenditure treated as EXOGENOUS (no control function). Endogeneity test: chi2(";
warnUntested = "WARNING: log total expenditure treated as EXOGENOUS and exogeneity is UNTESTED (no instruments supplied). Estimates are inconsistent if expenditure is endogenous.";
warnUnavail = "WARNING: log total expenditure treated as EXOGENOUS (no control function). Endogeneity test unavailable: auxiliary IV fit did not converge.";

{ w, intcpt, prices, totexp, instr, trueP } = _quaidsSyntheticDGP(500, 204, 0, 1);
n = cols(w);
aCtl = quaidsControlCreate();
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
aCtl.linear = 1; aCtl.maxiter = 1; aCtl.homogenous = 1;

/* ---------------- quaidsFit warning lines ---------------- */
output file = ^f1 reset;
qE = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
output off;
s = getf(f1, 0);
call check(strindx(s, warnTest, 1) == 1 and has(s, warnTest $+ ftos(n-1, "%*.*lf) = ", 1, 0)),
    "quaidsFit warning with instruments: exact lead text, chi2(n-1)");
st = numAfter(s, ") = ");
pv = numAfter(s, ", p = ");
call check(abs(st - qE.endogTestStat) <= 5e-4 and abs(pv - qE.endogTestPval) <= 5e-5,
    "quaidsFit warning prints the endogeneity statistic (3 decimals) and p-value (4 decimals) of qOut");

output file = ^f1 reset;
qE0 = quaidsFit(w, intcpt, prices, totexp, 0, aCtl);
output off;
s = getf(f1, 0);
call check(strindx(s, warnUntested, 1) == 1, "quaidsFit warning with instr = 0: exact \"exogeneity is UNTESTED\" text");

aCtlN = quaidsControlCreate();
aCtlN = quaidsSetExpenditureMode(aCtlN, "exogenous");
aCtlN.linear = 1; aCtlN.maxiter = 2; aCtlN.err = 1e-14; aCtlN.homogenous = 1;
output file = ^f1 reset;
qN = quaidsFit(w, intcpt, prices, totexp, instr, aCtlN);
output off;
s = getf(f1, 0);
call check(has(s, warnUnavail) and qN.endogTestReason $== "auxiliary IV fit did not converge",
    "quaidsFit warning when the auxiliary IV fit fails: \"Endogeneity test unavailable: <reason>.\"");

/* ---------------- printQuaids banner ---------------- */
output file = ^f1 reset;
print "MARKA:" 3.14159265;
call printQuaids(qE);
print "MARKB:" 3.14159265;
output off;
s = getf(f1, 0);
call check(strindx(s, "MARKA:", 1) == 1 and strindx(s, banner, 1) > 0 and strindx(s, banner, 1) < strindx(s, "LINEARIZED", 1) and strindx(s, banner, 1) < 40,
    "printQuaids (exogenous): the report starts with the warning banner");
call check(has(s, "Endogeneity test (auxiliary IV fit, Wald on u): chi2(" $+ ftos(n-1, "%*.*lf", 1, 0) $+ ") = ")
    and abs(numAfter(s, "Wald on u): chi2(" $+ ftos(n-1, "%*.*lf", 1, 0) $+ ") = ") - qE.endogTestStat) <= 5e-4
    and abs(numAfter(s, ", p = ") - qE.endogTestPval) <= 5e-5,
    "printQuaids (exogenous): banner reports the endogeneity test chi2(n-1), statistic and p-value as stored");
call check(has(s, "First-stage partial F (excluded instruments): ")
    and abs(numAfter(s, "First-stage partial F (excluded instruments): ") - qE.ivPartialF) <= 5e-4
    and abs(numAfter(s, "partial R-squared ") - qE.ivPartialRsq) <= 5e-5,
    "printQuaids (exogenous): banner reports the first-stage partial F (3 dec.) and partial R-squared (4 dec.)");
call check(not has(s, "INSTRUMENTAL REGRESSION"),
    "printQuaids (exogenous): no first-stage (instrumental regression) block");
call check(sameMarker(s), "printQuaids (exogenous) does not change the print format of a later print");

output file = ^f1 reset;
call printQuaids(qE0);
output off;
s = getf(f1, 0);
call check(strindx(s, banner, 1) == 1
    and has(s, "Exogeneity is UNTESTED (no instruments supplied). Estimates are inconsistent if expenditure is endogenous.")
    and not has(s, "Endogeneity test") and not has(s, "First-stage partial F"),
    "printQuaids (exogenous, instr = 0): banner says exogeneity is untested; no test or partial-F line");

output file = ^f1 reset;
call printQuaids(qN);
output off;
s = getf(f1, 0);
/* 0.8.0 (stage D): qN did not converge (maxiter = 2), so printQuaids' warning
   comes first and the banner follows it directly */
call check(qN.converged == 0 and strindx(s, "WARNING: this fit did not converge", 1) == 1
    and strindx(s, banner, 1) > 1 and strindx(s, banner, 1) < strindx(s, "TROUBLESHOOTING_GUIDE.md.", 1) + 40
    and has(s, "Endogeneity test unavailable: auxiliary IV fit did not converge")
    and has(s, "First-stage partial F (excluded instruments): "),
    "printQuaids (exogenous, test unavailable, not converged): warning, then the banner with the reason and still the partial F");

/* exogenous fit without intercept shifters (nint = 0): prints without error */
qE00 = quaidsFit(w, 0, prices, totexp, 0, aCtl);
output file = ^f1 reset;
call printQuaids(qE00);
output off;
s = getf(f1, 0);
call check(qE00.nint == 0 and strindx(s, banner, 1) == 1, "printQuaids (exogenous, nint = 0) completes and starts with the banner");

/* IV fit: no exogenous text */
aCtlIV = quaidsSetExpenditureMode(aCtl, "iv");
qIV = quaidsFit(w, intcpt, prices, totexp, instr, aCtlIV);
output file = ^f1 reset;
call printQuaids(qIV);
output off;
s = getf(f1, 0);
call check(has(s, "INSTRUMENTAL REGRESSION(S)") and not has(s, "WARNING") and not has(s, "EXOGENOUS") and not has(s, "exogenous"),
    "printQuaids (IV): first-stage block printed, no exogenous-mode text");

/* legacy wrapper: warning from the fit, then the banner */
output file = ^f1 reset;
{ b1, v1, b2, v2 } = quaids(w, intcpt, prices, totexp, instr, aCtl);
output off;
s = getf(f1, 0);
k1 = strindx(s, warnTest, 1);
k2 = strindx(s, banner, 1);
call check(k1 == 1 and k2 > k1, "legacy quaids() (exogenous): the quaidsFit warning, then the printQuaids banner");

/* ---------------- printQuaidsEndogeneity ---------------- */
eE = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aCtl);
output file = ^f1 reset;
print "MARKA:" 3.14159265;
call printQuaidsEndogeneity(eE);
print "MARKB:" 3.14159265;
output off;
s = getf(f1, 0);
call check(has(s, "EXPENDITURE-ENDOGENEITY TEST") and has(s, "Mode of the fit: exogenous   model: LA-AIDS")
    and has(s, "H0: log total expenditure is exogenous"),
    "printQuaidsEndogeneity (exogenous): header, mode and model, H0");
call check(abs(numAfter(s, "Wald (classical):  chi2(" $+ ftos(n-1, "%*.*lf", 1, 0) $+ ") = ") - eE.stat) <= 5e-4
    and abs(numAfter(s, ",  p = ") - eE.pval) <= 5e-5,
    "printQuaidsEndogeneity: classical Wald chi2(n-1) and p-value as stored");
call check(has(s, "Wald (robust):     " $+ eE.robustReason), "printQuaidsEndogeneity: robust line prints the reason it is not reported");
call check(has(s, "equation " $+ ftos(n-1, "%*.*lf", 1, 0) $+ ": ") and not has(s, "equation " $+ ftos(n, "%*.*lf", 1, 0) $+ ": ")
    and abs(numAfter(s, "equation 1: ") - eE.uCoef[1]) <= 5e-7,
    "printQuaidsEndogeneity: one u coefficient line per equation 1..n-1, values as stored (6 decimals)");
call check(abs(numAfter(s, "Weak-IV: partial F (classical) ") - eE.weakPartialF) <= 5e-4
    and has(s, "Stock-Yogo 10% maximal size value (guidance only): 16.38"),
    "printQuaidsEndogeneity: weak-IV summary line and the Stock-Yogo 10% value (L = 1: 16.38)");
call check(sameMarker(s), "printQuaidsEndogeneity does not change the print format of a later print");

eN = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aCtlN);
output file = ^f1 reset;
call printQuaidsEndogeneity(eN);
output off;
s = getf(f1, 0);
call check(eN.testValid == 0 and has(s, "Wald (classical):  unavailable -- auxiliary IV fit did not converge")
    and not has(s, "u coefficient (SE) by equation"),
    "printQuaidsEndogeneity (test unavailable): \"unavailable -- <reason>\", no u-coefficient block");

/* ---------------- printQuaidsWeakIV ---------------- */
wk = quaidsWeakIVFit(intcpt, prices, totexp, instr);
output file = ^f1 reset;
print "MARKA:" 3.14159265;
call printQuaidsWeakIV(wk);
print "MARKB:" 3.14159265;
output off;
s = getf(f1, 0);
call check(has(s, "WEAK-INSTRUMENT DIAGNOSTICS (first stage of log total expenditure)")
    and abs(numAfter(s, "Partial F (classical):          ") - wk.partialF) <= 5e-4
    and has(s, "F(1, " $+ ftos(wk.partialFDf2, "%*.*lf", 1, 0) $+ ")")
    and has(s, "Partial F (robust, HC1):"),
    "printQuaidsWeakIV: header, classical partial F with F(L, T-k), robust (HC1) line");
call check(has(s, "Primary statistic: classical") and has(s, "Stock-Yogo 2SLS max size 10/15/20/25%: 16.38 / ")
    and not has(s, "relative bias") and has(s, "Guidance only:"),
    "printQuaidsWeakIV (L = 1): primary classical, Stock-Yogo size row from 16.38, no relative-bias row, guidance line");
if wk.weak10Size;
    okW = has(s, "Weak at 10% maximal size: YES");
else;
    okW = has(s, "Weak at 10% maximal size: no");
endif;
call check(okW and sameMarker(s), "printQuaidsWeakIV: weak flag line matches weak10Size; print format unchanged afterwards");

rndseed 77;
wk3 = quaidsWeakIVFit(intcpt, prices, totexp, instr~rndn(rows(w), 30), 0, 0.5 + rndu(rows(w), 1));
output file = ^f1 reset;
call printQuaidsWeakIV(wk3);
output off;
s = getf(f1, 0);
call deleteFile(f1);
call check(wk3.ninst == 31 and has(s, "Stock-Yogo critical values: not tabulated for L = 31") and has(s, "Primary statistic: robust"),
    "printQuaidsWeakIV (L = 31, weighted): Stock-Yogo not tabulated note; robust primary under weights");

print;
print "-----------------------------------------------------------";
if nfail == 0;
    print ftos(ncheck, "EXOGENOUS PRINT FORMAT TEST: ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print ftos(nfail, "EXOGENOUS PRINT FORMAT TEST: %*.*lf CHECKS FAILED", 1, 0);;
    print ftos(ncheck, " (of %*.*lf total)", 1, 0);
endif;
print "-----------------------------------------------------------";
