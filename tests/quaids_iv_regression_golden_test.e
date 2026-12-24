/*
** quaids_iv_regression_golden_test.e
**
** D-C2.3 hard gate G0 (dev/EXOGENOUS_EXPENDITURE_MODE_DESIGN.md section
** 7.1): the default IV path of quaidsFit() must be BIT-IDENTICAL to the
** code before the exogenous-expenditure edit. Refits the 28-fit grid of
** tests/quaidsg0.src and compares every value with the golden dump
** tests/fixtures/g0/g0_iv_golden.fmt written by
** dev/experiments/dc2_exogenous/make_g0_golden.e from commit adce0bd
** (before any src/ change). Comparison is exact (==), no tolerance.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_iv_regression_golden_test.e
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
#include quaidsg0.src
#include quaidsg0print.src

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

load golden = fixtures/g0/g0_iv_golden;
now = _quaidsG0Run();

call check(rows(golden) == 260958, "golden dump has the recorded 260958 values");
call check(rows(now) == rows(golden), "IV-path dump has the same length as the golden dump");
if rows(now) == rows(golden);
    ndiff = sumc(now ./= golden);
    call check(ndiff == 0, "IV-path dump is bit-identical to the pre-D-C2.3 golden dump (28 fits, every numeric field)");
    if ndiff > 0;
        print "first differing index: " minindc(now .== golden);
    endif;
endif;

/* the new fields on an IV fit: exogenous = 0, test fields not filled (Q3) */
{ w, intcpt, prices, totexp, instr, trueP } = _quaidsSyntheticDGP(400, 20261223, 1, 1);
aCtl = quaidsControlCreate();
aCtl.linear = 1; aCtl.maxiter = 1;
q = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
call check(q.exogenous == 0 and q.endogTestValid == 0 and scalmiss(q.endogTestStat)
    and scalmiss(q.ivPartialF) and q.endogTestReason $== "",
    "IV fit: exogenous = 0, endogTest*/ivPartial* not filled by quaidsFit (owner decision Q3)");

/* a hand-built quaidsControl without the new field keeps the IV path */
struct quaidsControl hCtl;
hCtl.maxiter = 1; hCtl.alpha0 = 0; hCtl.othnam = ""; hCtl.linear = 1;
hCtl.homogenous = 1; hCtl.err = .0001; hCtl.b0 = 0; hCtl.relax = 1;
qh = quaidsFit(w, intcpt, prices, totexp, instr, hCtl);
call check(qh.exogenous == 0 and maxc(maxc(abs(qh.bestB - q.bestB))) == 0,
    "hand-built quaidsControl with exogenous unset ({}) runs the IV path unchanged");

/* G0 print golden: IV-mode printQuaids() output for five fits, generated
   at adce0bd (dev/experiments/dc2_exogenous/make_print_golden.e), must be
   unchanged byte for byte (line endings normalized) */
output file = .g0_print_now.txt reset;
screen off;
_quaidsG0PrintAll();
screen on;
output off;
pNow = strreplace(getf(".g0_print_now.txt", 0), chrs(13), "");
pGold = strreplace(getf("fixtures/g0/g0_print_golden.txt", 0), chrs(13), "");
call deleteFile(".g0_print_now.txt");
call check(strlen(pGold) > 50000 and pNow $== pGold,
    "IV-mode printQuaids output (5 fits) is identical to the pre-D-C2.3 print golden");

print;
print "-----------------------------------------------------------";
if nfail == 0;
    print ftos(ncheck, "G0 IV GOLDEN TEST: ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print ftos(nfail, "G0 IV GOLDEN TEST: %*.*lf CHECKS FAILED", 1, 0);;
    print ftos(ncheck, " (of %*.*lf total)", 1, 0);
endif;
print "-----------------------------------------------------------";
