/*
** quaids_stage_d_test.e
**
** Stage D (fresh-user audit, 0.8.0 behaviour changes). In-process checks;
** the refusals themselves are the guard_error_cases scripts.
**   printQuaids       a fit that did not converge prints a warning first;
**                     a converged fit prints no warning (its output is the
**                     G0 print golden, unchanged)
**   quaidsFit         the new row-count guard accepts the valid forms:
**                     intcpt = 0, instr = 0 in exogenous mode, a weight
**   quaidsRobustFit   U8: a matching weight (and no weight on an unweighted
**                     fit) still gives the same result as before
**   quaidsRobustBootstrapFit  U11: bestB/bestV/bestSE equal
**                     quaidsRobustBootstrapCovariance() on the same draws
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_stage_d_test.e
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidsrobust.src
#include ../src/quaidsendog.src
#include quaidsfixtures.src;

nfail = 0;
ncheck = 0;

proc (0) = check(cond, label);
    ncheck = ncheck + 1;
    if cond;
        print "PASS  " $+ label;
    else;
        print "FAIL  " $+ label;
        nfail = nfail + 1;
    endif;
endp;

proc (1) = has(sa, needle);
    retp(maxc(strindx(sa, needle, 1)) > 0);
endp;

proc (1) = capPrint(struct quaidsOut q);
    local sa;
    screen off;
    output file = stage_d_capture.txt reset;
    call printQuaids(q);
    output off;
    screen on;
    sa = getf("stage_d_capture.txt", 0);
    call deleteFile("stage_d_capture.txt");
    retp(sa);
endp;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(400, 11, 1, 1);

/* ---- printQuaids convergence warning ---- */
aN = quaidsControlCreate();
aN.linear = 0;
aN.maxiter = 2;
qN = quaidsFit(w, intcpt, prices, totexp, instr, aN);
sa = capPrint(qN);
call check(qN.converged == 0 and has(sa, "WARNING: this fit did not converge"), "printQuaids: non-converged fit prints the warning");
call check(strindx(sa, "WARNING: this fit did not converge", 1) < strindx(sa, "INSTRUMENTAL REGRESSION", 1), "printQuaids: the warning comes before the first table");

aL = quaidsControlCreate();
aL.linear = 1;
aL.maxiter = 1;
qL = quaidsFit(w, intcpt, prices, totexp, instr, aL);
sa = capPrint(qL);
call check(qL.converged == 1 and not has(sa, "WARNING: this fit"), "printQuaids: converged fit prints no warning");

/* ---- quaidsFit row-count guard: valid forms still run ---- */
q0 = quaidsFit(w, 0, prices, totexp, instr, aL);
call check(q0.converged == 1 and q0.nint == 0, "quaidsFit: intcpt = 0 still accepted");
aX = quaidsSetExpenditureMode(aL, "exogenous");
qX = quaidsFit(w, intcpt, prices, totexp, 0, aX);
call check(qX.converged == 1 and qX.nu == 0, "quaidsFit: instr = 0 in exogenous mode still accepted");
rndseed 7;
wt = .5 + rndu(rows(w), 1);
qW = quaidsFit(w, intcpt, prices, totexp, instr, aL, wt);
call check(qW.converged == 1 and qW.weighted == 1, "quaidsFit: a T x 1 weight still accepted");

/* ---- U8: matching calls still work and are unchanged ---- */
rW = quaidsRobustFit(qW, w, prices, totexp, aL, 0, wt);
rW2 = quaidsRobustFit(qW, w, prices, totexp, aL, weight=wt);
call check(maxc(maxc(abs(rW.se - rW2.se))) == 0 and minc(vec(rW.se)) > 0, "quaidsRobustFit: weighted fit with its weight (positional and keyword) runs");
rU = quaidsRobustFit(qL, w, prices, totexp, aL);
rU0 = quaidsRobustFit(qL, w, prices, totexp, aL, 0, 0);
call check(maxc(maxc(abs(rU.se - rU0.se))) == 0 and minc(vec(rU.se)) > 0, "quaidsRobustFit: unweighted fit, no weight or weight = 0, runs");
call check(maxc(maxc(abs(rW.se - rU.se))) > 1e-8, "quaidsRobustFit: the weighted and unweighted sandwiches differ (why the guard matters)");
rW5 = quaidsRobustFit(qW, w, prices, totexp, aL, weight=5*wt);
call check(maxc(maxc(abs(rW5.se - rW.se)./rW.se)) < 1e-10, "quaidsRobustFit: a rescaled copy of the fit's weight is accepted and gives the same sandwich");
rU1 = quaidsRobustFit(qL, w, prices, totexp, aL, weight=ones(rows(w), 1));
call check(maxc(maxc(abs(rU1.se - rU.se))) < 1e-12, "quaidsRobustFit: a constant weight on an unweighted fit is accepted and equals no weight");
/* a rescaled weight has a different sum and is refused (guard script);
   the same vector gives the same SEs as the fit's normalization */

/* ---- U11: bootstrap full-basis fields ---- */
rb = quaidsRobustBootstrapFit(w, intcpt, prices, totexp, instr, aL, 5, 0, 11);
{ bF, vF } = quaidsRobustBootstrapCovariance(qL, rb, aL);
call check(rb.nCompleted >= 2 and maxc(maxc(abs(rb.bestB - qL.bestB))) == 0, "bootstrap: bestB = the base fit's qOut.bestB");
call check(maxc(maxc(abs(rb.bestV - vF))) == 0, "bootstrap: bestV = quaidsRobustBootstrapCovariance()");
call check(maxc(maxc(abs(rb.bestSE - reshape(sqrt(diag(vF)), cols(bF), rows(bF))'))) == 0 and rows(rb.bestSE) == rows(qL.bestB)
    and cols(rb.bestSE) == cols(qL.bestB), "bootstrap: bestSE = sqrt(diag(bestV)) in bestB's shape");
rbW = quaidsRobustBootstrapFit(w, intcpt, prices, totexp, instr, aL, 5, 0, 11, wt);
{ bFW, vFW } = quaidsRobustBootstrapCovariance(qW, rbW, aL);
call check(maxc(maxc(abs(rbW.bestV - vFW))) == 0 and maxc(maxc(abs(rbW.bestB - qW.bestB))) < 1e-10, "bootstrap (weighted): bestV = the two-step result; bestB = qOut.bestB (the base fit uses the normalized weight: rounding only)");

print;
if nfail == 0;
    print "ALL " $+ ftocv(ncheck, 1, 0) $+ " CHECKS PASSED";
else;
    print "" $+ ftocv(nfail, 1, 0) $+ " CHECKS FAILED";
endif;
