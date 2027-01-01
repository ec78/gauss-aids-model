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

/* the lines of a text file, CR removed */
proc (1) = g0Lines(fname);
    local fh, sa, cls;
    fh = fopen(fname, "r");
    sa = fgetsat(fh, 1000000);
    cls = close(fh);
    retp(strreplace(sa, chrs(13), ""));
endp;

/* 1 only if gNew is gOld with the O18 warning block (exact text, the
   iteration count and last change of that fit) inserted before old lines
   348 and 844, and nothing else changed */
proc (1) = g0ReissueOk(gOld, gNew);
    local w2, w3, b1, b2;
    if rows(gOld) /= 1643 or rows(gNew) /= rows(gOld) + 8;
        retp(0);
    endif;
    w2 = "         The estimates, standard errors and tests below are not valid results;";
    w3 = "         raise aCtl.maxiter, change the start, or see TROUBLESHOOTING_GUIDE.md.";
    b1 = "WARNING: this fit did not converge (qOut.converged = 0, 200 iterations, last change 7.987)." $| w2 $| w3 $| "";
    b2 = "WARNING: this fit did not converge (qOut.converged = 0, 200 iterations, last change 190.8)." $| w2 $| w3 $| "";
    if not (gNew[1:347] $== gOld[1:347]);
        retp(0);
    endif;
    if not (gNew[348:351] $== b1);
        retp(0);
    endif;
    if not (gNew[352:847] $== gOld[348:843]);
        retp(0);
    endif;
    if not (gNew[848:851] $== b2);
        retp(0);
    endif;
    if not (gNew[852:rows(gNew)] $== gOld[844:rows(gOld)]);
        retp(0);
    endif;
    retp(1);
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

/* G0 print golden: IV-mode printQuaids() output for five fits. The
   original golden, generated at adce0bd
   (dev/experiments/dc2_exogenous/make_print_golden.e), is kept unchanged as
   fixtures/g0/g0_print_golden.pre-o18.txt. Owner decision O18 (stage D,
   0.8.0) re-issued fixtures/g0/g0_print_golden.txt additions-only: the
   printQuaids() warning for a fit that did not converge adds one 4-line
   block before fits 3 and 4 (iterated AIDS and QUAIDS, maxiter 200, which
   do not converge). The output must equal the re-issued golden byte for
   byte (line endings normalized), and the re-issued golden must equal the
   original plus exactly those two blocks at those positions; the negative
   cases below show that check rejects any other difference. */
output file = .g0_print_now.txt reset;
screen off;
_quaidsG0PrintAll();
screen on;
output off;
pNow = strreplace(getf(".g0_print_now.txt", 0), chrs(13), "");
pGold = strreplace(getf("fixtures/g0/g0_print_golden.txt", 0), chrs(13), "");
call deleteFile(".g0_print_now.txt");
call check(strlen(pGold) > 50000 and pNow $== pGold,
    "IV-mode printQuaids output (5 fits) is identical to the O18 re-issued print golden");

gOld = g0Lines("fixtures/g0/g0_print_golden.pre-o18.txt");
gNew = g0Lines("fixtures/g0/g0_print_golden.txt");
call check(rows(gOld) == 1643 and gOld[348] $== "INSTRUMENTAL REGRESSION(S)" and gOld[844] $== "INSTRUMENTAL REGRESSION(S)",
    "kept pre-O18 golden: 1643 lines, fits 3 and 4 start at lines 348 and 844");
call check(g0ReissueOk(gOld, gNew), "O18 golden = pre-O18 golden plus exactly two warning blocks, before lines 348 and 844");

/* negative cases: every other difference is rejected */
t = gNew; t[100] = t[100] $+ " ";
call check(not g0ReissueOk(gOld, t), "negative: a changed line outside the blocks is rejected");
t = gNew[1:347] $| gNew[349:351] $| gNew[348] $| gNew[352:rows(gNew)];
call check(not g0ReissueOk(gOld, t), "negative: a reordered warning block is rejected");
t = gNew[1:346] $| gOld[347] $| gNew[347:rows(gNew)];
call check(not g0ReissueOk(gOld, t), "negative: a block one line late (extra line) is rejected");
t = gNew $| "";
call check(not g0ReissueOk(gOld, t), "negative: an extra trailing line is rejected");
t = gNew; t[849] = "         The estimates below are fine;";
call check(not g0ReissueOk(gOld, t), "negative: changed warning text is rejected");
t = gNew[1:347] $| gNew[352:rows(gNew)];
call check(not g0ReissueOk(gOld, t), "negative: a missing block is rejected");
t = gNew; t[848] = "WARNING: this fit did not converge (qOut.converged = 0, 199 iterations, last change 190.8).";
call check(not g0ReissueOk(gOld, t), "negative: a changed warning count is rejected");

print;
print "-----------------------------------------------------------";
if nfail == 0;
    print ftos(ncheck, "G0 IV GOLDEN TEST: ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print ftos(nfail, "G0 IV GOLDEN TEST: %*.*lf CHECKS FAILED", 1, 0);;
    print ftos(ncheck, " (of %*.*lf total)", 1, 0);
endif;
print "-----------------------------------------------------------";
