/*
** quaids_endogeneity_test.e
**
** D-C2.3 expenditure-endogeneity test (dev/EXOGENOUS_EXPENDITURE_MODE_DESIGN.md
** sections 3.3 and 7.2): quaidsExogeneityTest() (Wald on the u row of an
** IV fit), quaidsEndogeneityFit() in both expenditure modes, the
** auxiliary-IV-fit identity behind quaidsOut.endogTestStat, the robust
** (HC1 / CR1) variant, and the "unavailable" path. Synthetic data from
** tests/quaidsfixtures.src _quaidsSyntheticDGP (endogenous switch).
** External checks of the same statistic on Blanciforti86 against R
** systemfit / numpy are in quaids_exogenous_published_test.e. Size and
** power are D-C2.4, not this file.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_endogeneity_test.e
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

proc (1) = handWald(bestB, v, n);
    local r, idx, rv;
    r = rows(bestB);
    idx = seqa(r, r, n-1);
    rv = vec(bestB);
    retp(rv[idx]'inv(v[idx, idx])*rv[idx]);
endp;

/* ---------------- endogenous DGP, LA-AIDS ---------------- */
/* _quaidsSyntheticDGP's own endogeneity is weak (u sd 0.1 times rho ~ 0.5
   against share noise sd 2); strengthen it here by adding u*c (c sums to
   zero across goods, so adding-up holds) -- u = totexp - 0.85*instr exactly */
{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(400, 11, 0, 1);
n = cols(w);
w = w + (totexp - 0.85*instr)*(10~-10~0~0~0);
aCtl = quaidsControlCreate();
aCtl.linear = 1; aCtl.maxiter = 1;
qIV = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
{ st, pv, df } = quaidsExogeneityTest(qIV);
hw = handWald(qIV.bestB, qIV.bestV, n);
call check(abs(st - hw) < 1e-10*hw and df == n-1 and abs(pv - cdfchic(hw, n-1)) < 1e-14,
    "quaidsExogeneityTest = hand Wald on the u row of vec(bestB) (classical bestV), df n-1");
call check(pv < 0.01, "endogenous DGP (u enters the share errors): exogeneity rejected at 1%");
call check(qIV.exogenous == 0 and qIV.endogTestValid == 0 and scalmiss(qIV.endogTestStat),
    "IV-mode quaidsOut: exogenous = 0, endogTest fields not filled (the test is quaidsExogeneityTest)");

/* a caller-supplied v: the statistic is linear in inv(v). (No robust
   covariance is used here: quaidsRobustFit()'s covariance was mis-scaled,
   T times too large, before 0.6.1; 0.6.1 fixes it, but re-enabling the
   robust endogeneity Wald on the fixed covariance is pending, so it is
   withheld everywhere; see below.) */
{ s2v, p2v, d2v } = quaidsExogeneityTest(qIV, 2*qIV.bestV);
call check(abs(s2v - st/2) < 1e-10*st and abs(s2v - handWald(qIV.bestB, 2*qIV.bestV, n)) < 1e-10*st,
    "quaidsExogeneityTest(qOut, v): uses the supplied covariance (v = 2*bestV halves the statistic)");

/* u-block covariance not positive definite: test unavailable, reason given */
r9 = rows(qIV.bestB);
vBad = qIV.bestV;
vBad[seqa(r9, r9, n-1), .] = 0;
vBad[., seqa(r9, r9, n-1)] = 0;
{ okB, sB, pB, dB, rsB, uB, useB } = _quaidsUWald(qIV.bestB, vBad, n);
{ sB2, pB2, dB2 } = quaidsExogeneityTest(qIV, vBad);
call check(okB == 0 and scalmiss(sB) and rsB $== "u-block covariance not positive definite" and scalmiss(sB2),
    "singular u-block covariance: test unavailable (missing), reason \"u-block covariance not positive definite\"");

/* quaidsEndogeneityFit, IV mode */
e = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aCtl);
call check(e.mode $== "iv" and e.testValid == 1 and abs(e.stat - st) < 1e-12*st and e.df == n-1,
    "quaidsEndogeneityFit (IV mode): classical statistic equals quaidsExogeneityTest");
call check(e.robustValid == 0 and scalmiss(e.robustStat) and scalmiss(e.robustPval) and e.robustType $== "HC1"
    and strindx(e.robustReason, "mis-scaled", 1) > 0 and strindx(e.robustReason, "0.6.1", 1) > 0,
    "robust endogeneity Wald withheld: robustValid 0, statistic missing, reason names the quaidsRobustFit scaling bug");
call check(maxc(abs(e.uCoef - qIV.bestB[rows(qIV.bestB), 1:n-1]')) < 1e-14, "uCoef is the u row of the IV fit (equations 1..n-1)");
wk = quaidsWeakIVFit(intcpt, prices, totexp, instr);
call check(abs(e.weakPartialF - wk.partialF) < 1e-12*wk.partialF and abs(e.weakRobustF - wk.robustF) < 1e-12*wk.robustF,
    "quaidsEndogeneityFit weak-IV fields equal quaidsWeakIVFit");
call printQuaidsEndogeneity(e);

/* cluster-robust */
cl = ceil(seqa(1, 1, rows(w))/10);
ec = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aCtl, cl);
wkc = quaidsWeakIVFit(intcpt, prices, totexp, instr, cl);
call check(ec.robustType $== "CR1" and ec.robustValid == 0 and scalmiss(ec.robustStat) and ec.weakRobustType $== "CR1"
    and abs(ec.weakRobustF - wkc.robustF) < 1e-12*wkc.robustF and abs(ec.stat - st) < 1e-12*st,
    "clusterId: robust Wald still withheld; weak-IV robust F is CR1 and equals quaidsWeakIVFit; classical Wald unchanged");

/* ---------------- exogenous mode ---------------- */
struct quaidsControl aEx;
aEx = aCtl;
aEx = quaidsSetExpenditureMode(aEx, "exogenous");
qEx = quaidsFit(w, intcpt, prices, totexp, instr, aEx);
call check(qEx.exogenous == 1 and qEx.nu == 0 and qEx.endogTestValid == 1 and abs(qEx.endogTestStat - st) < 1e-10*st,
    "exogenous LA-AIDS fit: endogTestStat equals the Wald of the IV fit on the same data (LA has no start value)");
ee = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aEx);
call check(ee.mode $== "exogenous" and abs(ee.stat - st) < 1e-10*st and ee.robustValid == 0 and scalmiss(ee.robustStat),
    "quaidsEndogeneityFit (exogenous mode): same classical statistic as IV mode; robust withheld");

/* exogenous DGP: same estimator, should not reject at 1% here (one seed, descriptive) */
{ w0, i0, p0, x0, z0, tp0 } = _quaidsSyntheticDGP(400, 11, 0, 0);
q0 = quaidsFit(w0, i0, p0, x0, z0, aCtl);
{ s0, pv0, d0 } = quaidsExogeneityTest(q0);
print "exogenous DGP: Wald " s0 " p " pv0;
call check(pv0 > 0.01, "exogenous DGP (no u in the share errors): exogeneity not rejected at 1% (seed 11, descriptive)");

/* ---------------- iterated AIDS: auxiliary fit started at H0 ---------------- */
aI = quaidsControlCreate();
aI.linear = 1; aI.maxiter = 200;
aIx = quaidsSetExpenditureMode(aI, "exogenous");
qIx = quaidsFit(w, intcpt, prices, totexp, instr, aIx);
aI.b0 = qIx.homogB|zeros(1, n);
qIa = quaidsFit(w, intcpt, prices, totexp, instr, aI);
{ sa, pa, da } = quaidsExogeneityTest(qIa);
print "iterated AIDS: exogenous converged " qIx.converged " aux IV converged " qIa.converged " stat " qIx.endogTestStat " " sa;
call check(qIa.converged == 1 and qIx.endogTestValid == 1 and abs(qIx.endogTestStat - sa) < 1e-10*sa,
    "iterated AIDS: endogTestStat = Wald of the IV fit started at b0 = homogB|0 (the auxiliary fit)");

/* unavailable: auxiliary fit cannot converge in 2 iterations */
struct quaidsControl aU;
aU = aIx;
aU.maxiter = 2;
qU = quaidsFit(w, intcpt, prices, totexp, instr, aU);
call check(qU.endogTestValid == 0 and scalmiss(qU.endogTestStat) and qU.endogTestReason $== "auxiliary IV fit did not converge",
    "maxiter = 2: test unavailable, statistic missing, reason \"auxiliary IV fit did not converge\"");
eU = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aU);
call check(eU.testValid == 0 and eU.robustValid == 0 and eU.testReason $== "auxiliary IV fit did not converge"
    and abs(eU.weakPartialF - wk.partialF) < 1e-12*wk.partialF,
    "quaidsEndogeneityFit unavailable path: no Wald, weak-IV statistics still reported");
call printQuaidsEndogeneity(eU);

/* instr = 0 in exogenous mode: untested */
qN = quaidsFit(w, intcpt, prices, totexp, 0, aEx);
call check(qN.endogTestValid == 0 and qN.endogTestReason $== "no instruments" and scalmiss(qN.ivPartialF),
    "exogenous mode with instr = 0: endogeneity untested, reason \"no instruments\", no weak-IV statistics");

print;
print "-----------------------------------------------------------";
if nfail == 0;
    print ftos(ncheck, "ENDOGENEITY TEST: ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print ftos(nfail, "ENDOGENEITY TEST: %*.*lf CHECKS FAILED", 1, 0);;
    print ftos(ncheck, " (of %*.*lf total)", 1, 0);
endif;
print "-----------------------------------------------------------";
