/*
** quaids_exog_robust_test.e
**
** Stage O13 (owner decision O13, dev/experiments/dc2_exogenous/README.md
** section 5 item 6): quaidsRobustFit() / quaidsRobustCovariance() on
** exogenous-expenditure fits, against the public docs
** (docs/command-reference/quaidsRobustFit.md: "the design has no u column
** when qOut.nu == 0").
**
** Independent check: for LA-AIDS (and QUAIDS with maxiter = 1) with
** homogenous = 0 the exogenous point estimate is OLS (or WLS) per equation
** on [1, intcpt, ln p, lx (, lx^2)], so the robust covariance must equal
** the per-equation sandwich computed here by hand from the raw data, with
** the small-sample factor the robust docs and
** tests/fixtures/published/generate_r_robust_reference.R state (HC1:
** T/(T-k); CR1: (G/(G-1))((T-1)/(T-k)); k = regressors in one equation;
** weighted: bread X'WX, score w_t x_t e_t, weights normalized to sum T).
** That R script's committed numbers are for IV-mode fits (they include
** u) and are not reused here; no exogenous-mode robust number is claimed
** beyond the hand formula. Data: Blanciforti86 rows 1-32 (8 blocks of 4
** years as clusters) and the synthetic fixture.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_exog_robust_test.e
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

proc (1) = maxAbs(a, b);
    retp(maxc(maxc(abs(a - b))));
endp;

proc (1) = relErr(a, b);
    retp(maxc(maxc(abs(a - b)./abs(b))));
endp;

/* Per-equation (weighted) OLS and its HC1/CR1 standard errors by hand.
   X: T x k regressors; y: T x m shares; wt: T x 1 weights or scalar 0;
   cl: T x 1 cluster labels or scalar 0. Returns { b (k x m), se (k x m) }. */
proc (2) = handSandwich(X, y, wt, cl);
    local T, k, m, wn, b, A, Ai, se, i, e, s, G, un, D, sg, c;
    T = rows(X);
    k = cols(X);
    m = cols(y);
    if rows(wt) == 1;
        wn = ones(T, 1);
    else;
        wn = wt*T/sumc(wt);
    endif;
    A = X'(X.*wn);
    Ai = invpd(A);
    b = Ai*(X.*wn)'y;
    se = zeros(k, m);
    if rows(cl) == 1;
        G = T;
    else;
        un = unique(cl, 1);
        G = rows(un);
        D = cl .== un';
    endif;
    c = (G/(G-1))*((T-1)/(T-k));
    i = 1;
    do while i <= m;
        e = y[., i] - X*b[., i];
        s = wn.*X.*e;
        if rows(cl) == 1;
            sg = s;
        else;
            sg = D's;
        endif;
        se[., i] = sqrt(diag(Ai*(c*(sg'sg))*Ai));
        i = i + 1;
    endo;
    retp(b, se);
endp;

/* HC1/CR1 sandwich by hand for given residuals E (T x m) on regressors X:
   used for homogenous = 1, where the point estimate is restricted FGLS (not
   per-equation OLS) and the sandwich is conditional on it */
proc (1) = handSandwichE(X, E, cl);
    local T, k, m, Ai, se, i, s, G, un, D, sg, c;
    T = rows(X);
    k = cols(X);
    m = cols(E);
    Ai = invpd(X'X);
    se = zeros(k, m);
    if rows(cl) == 1;
        G = T;
    else;
        un = unique(cl, 1);
        G = rows(un);
        D = cl .== un';
    endif;
    c = (G/(G-1))*((T-1)/(T-k));
    i = 1;
    do while i <= m;
        s = X.*E[., i];
        if rows(cl) == 1;
            sg = s;
        else;
            sg = D's;
        endif;
        se[., i] = sqrt(diag(Ai*(c*(sg'sg))*Ai));
        i = i + 1;
    endo;
    retp(se);
endp;

proc (1) = readWholeFile(fname);
    retp(getf(fname, 0));
endp;

/* =================== Blanciforti86 =================== */
data = loadd("fixtures/published/blanciforti86_food32.csv");
wB = data[., "wFood1" "wFood2" "wFood3" "wFood4"];
pB = ln(data[., "pFood1" "pFood2" "pFood3" "pFood4"]);
xB = ln(data[., "xFood"]);
zB = ln(data[., "xAgg"]);
clB = ceil(seqa(1, 1, 32)/4);
nB = 4;

aCtl = quaidsControlCreate();
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
aCtl.linear = 1; aCtl.maxiter = 1; aCtl.homogenous = 0;
q = quaidsFit(wB, 0, pB, xB, 0, aCtl);
qInstr = quaidsFit(wB, 0, pB, xB, zB, aCtl);
r = quaidsRobustFit(q, wB, pB, xB, aCtl);
rc = quaidsRobustFit(q, wB, pB, xB, aCtl, clB);
rz = quaidsRobustFit(qInstr, wB, pB, xB, aCtl);
rzc = quaidsRobustFit(qInstr, wB, pB, xB, aCtl, clB);
lx = xB - pB*meanc(wB);
Xla = ones(32, 1)~pB~lx;
{ bH, seH } = handSandwich(Xla, wB[., 1:nB-1], 0, 0);
{ bHc, seHc } = handSandwich(Xla, wB[., 1:nB-1], 0, clB);
call check(rows(r.se) == 6 and cols(r.se) == nB and maxAbs(q.bestB[., 1:nB-1], bH) < 1e-9,
    "Blanciforti86 exogenous LA-AIDS hom=0: robust se is 6 x 4 (no u row); bestB is per-equation OLS");
call check(relErr(r.se[., 1:nB-1], seH) < 1e-9, "Blanciforti86 exogenous LA-AIDS hom=0: HC1 se equal the per-equation HC1 sandwich by hand");
call check(relErr(rc.se[., 1:nB-1], seHc) < 1e-9 and rc.nClusters == 8,
    "Blanciforti86 exogenous LA-AIDS hom=0, 8 clusters: CR1 se equal the per-equation CR1 sandwich by hand");
call check(maxAbs(rz.se, r.se) == 0 and maxAbs(rzc.se, rc.se) == 0 and maxAbs(rz.b, r.b) == 0,
    "exogenous robust se (HC1 and CR1) identical with and without instruments (instruments not used in estimation)");
{ bF, vF } = quaidsRobustCovariance(q, r, aCtl);
call check(maxAbs(r.b, q.bestB) == 0 and maxAbs(bF, q.bestB) == 0 and maxc(abs(sqrt(diag(vF)) - vec(r.se))) < 1e-14,
    "exogenous hom=0: rOut.b is bestB and quaidsRobustCovariance is the identity expansion");

/* QUAIDS, maxiter = 1: lx^2 enters as a regressor. lx and lx^2 are nearly
   collinear on these 32 years (cond(X'X) about 1.7e9), so the two solvers
   agree to about 1e-7 relative here; checked at 1e-6 relative */
aCtlQ = quaidsControlCreate();
aCtlQ = quaidsSetExpenditureMode(aCtlQ, "exogenous");
aCtlQ.linear = 0; aCtlQ.maxiter = 1; aCtlQ.homogenous = 0;
qQ = quaidsFit(wB, 0, pB, xB, 0, aCtlQ);
rQ = quaidsRobustFit(qQ, wB, pB, xB, aCtlQ);
rQc = quaidsRobustFit(qQ, wB, pB, xB, aCtlQ, clB);
Xqa = Xla~(lx^2);
{ bQ, seQ } = handSandwich(Xqa, wB[., 1:nB-1], 0, 0);
{ bQc, seQc } = handSandwich(Xqa, wB[., 1:nB-1], 0, clB);
call check(rows(rQ.se) == 7 and maxAbs(qQ.bestB[., 1:nB-1], bQ) < 1e-6*maxc(maxc(abs(bQ))),
    "Blanciforti86 exogenous QUAIDS (maxiter=1) hom=0: 7 robust rows (no u); bestB is per-equation OLS on [1, ln p, lx, lx^2] (1e-6 rel.)");
call check(relErr(rQ.se[., 1:nB-1], seQ) < 1e-6 and relErr(rQc.se[., 1:nB-1], seQc) < 1e-6,
    "Blanciforti86 exogenous QUAIDS (maxiter=1) hom=0: HC1 and CR1 se equal the hand sandwich (1e-6 rel.)");

/* =================== synthetic, with intercept shifter and weights =================== */
{ w, intcpt, prices, totexp, instr, trueP } = _quaidsSyntheticDGP(600, 31, 0, 0);
n = cols(w);
tobs = rows(w);
rndseed 7703;
wt = 0.3 + 1.7*rndu(tobs, 1);
cl = ceil(seqa(1, 1, tobs)/12);
aCtl = quaidsControlCreate();
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
aCtl.linear = 1; aCtl.maxiter = 1; aCtl.homogenous = 0;
qW = quaidsFit(w, intcpt, prices, totexp, instr, aCtl, wt);
rW = quaidsRobustFit(qW, w, prices, totexp, aCtl, 0, wt);
rWc = quaidsRobustFit(qW, w, prices, totexp, aCtl, cl, wt);
X = ones(tobs, 1)~intcpt~prices~(totexp - prices*meanc(w));
{ bW, seW } = handSandwich(X, w[., 1:n-1], wt, 0);
{ bWc, seWc } = handSandwich(X, w[., 1:n-1], wt, cl);
call check(maxAbs(qW.bestB[., 1:n-1], bW) < 1e-9, "weighted exogenous LA-AIDS hom=0: bestB is per-equation WLS");
call check(relErr(rW.se[., 1:n-1], seW) < 1e-9, "weighted exogenous LA-AIDS hom=0: HC1 se equal the weighted hand sandwich");
call check(relErr(rWc.se[., 1:n-1], seWc) < 1e-9 and rWc.nClusters == 50,
    "weighted exogenous LA-AIDS hom=0, 50 clusters: CR1 se equal the weighted hand sandwich");
rW3 = quaidsRobustFit(qW, w, prices, totexp, aCtl, cl, 5*wt);
call check(relErr(rW3.se, rWc.se) < 1e-10, "exogenous robust se invariant to rescaling the weight");

/* homogenous = 1: reduced basis without u, expansion back to bestB's basis */
aCtl.homogenous = 1;
qH = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
rH = quaidsRobustFit(qH, w, prices, totexp, aCtl, cl);
{ bHF, vHF } = quaidsRobustCovariance(qH, rH, aCtl);
call check(rows(rH.b) == 1 + qH.nint + (n-1) + 1 and cols(rH.b) == n-1 and rows(rH.v) == rows(rH.b)*(n-1),
    "exogenous hom=1: robust basis is 1 + nint + (n-1) relative prices + lx (no u), n-1 equations");
call check(maxAbs(bHF, qH.bestB) == 0 and rows(vHF) == rows(qH.bestV) and maxAbs(vHF, vHF') < 1e-14 and minc(diag(vHF)) >= 0,
    "exogenous hom=1: quaidsRobustCovariance returns bestB and a symmetric covariance in bestB's basis");
/* value check: residuals from bestB (absolute-price basis, which under
   homogeneity gives the same fitted shares as the relative-price basis),
   sandwich on the reduced design [1, intcpt, p_j - p_n (j < n), lx] */
lxH = totexp - prices*meanc(w);
fitH = (ones(tobs, 1)~intcpt~prices~lxH)*qH.bestB;
EH = w[., 1:n-1] - fitH[., 1:n-1];
XH = ones(tobs, 1)~intcpt~(prices[., 1:n-1] - prices[., n])~lxH;
seHH = handSandwichE(XH, EH, cl);
call check(relErr(rH.se, seHH) < 1e-9,
    "exogenous hom=1, 50 clusters: CR1 se equal a hand sandwich on the reduced design with residuals from bestB");

/* silent, and printQuaidsRobust does not leak its format */
output file = exog_robust_probe.txt reset;
print "BEGIN-SILENT";
rP = quaidsRobustFit(qH, w, prices, totexp, aCtl, cl);
{ bP, vP } = quaidsRobustCovariance(qH, rP, aCtl);
print "END-SILENT";
/* the package printers end with format /rd 16,8 (tests/quaids_print_format_test.e);
   set that format explicitly so the check does not depend on GAUSS's
   start-up default, and compare a marker printed before and after */
format /rd 16,8;
print "MARKA:" 3.14159265;
call printQuaidsRobust(rP);
print "MARKB:" 3.14159265;
output off;
s = readWholeFile("exog_robust_probe.txt");
call deleteFile("exog_robust_probe.txt");
k1 = strindx(s, "BEGIN-SILENT", 1);
k2 = strindx(s, "END-SILENT", 1);
call check(k1 > 0 and k2 > k1 and k2 - k1 < 20 and strindx(s, "WARNING", 1) == 0,
    "quaidsRobustFit/quaidsRobustCovariance on an exogenous fit print nothing (no warning)");
call check(strsect(s, strindx(s, "MARKA:", 1) + 6, 18) $== strsect(s, strindx(s, "MARKB:", 1) + 6, 18) and strindx(s, "MARKB:", 1) > 0,
    "printQuaidsRobust on an exogenous fit leaves the print format as it found it (marker before = after)");

print;
print "-----------------------------------------------------------";
if nfail == 0;
    print ftos(ncheck, "EXOGENOUS ROBUST TEST: ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print ftos(nfail, "EXOGENOUS ROBUST TEST: %*.*lf CHECKS FAILED", 1, 0);;
    print ftos(ncheck, " (of %*.*lf total)", 1, 0);
endif;
print "-----------------------------------------------------------";
