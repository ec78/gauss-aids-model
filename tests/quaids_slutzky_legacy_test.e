/*
** quaids_slutzky_legacy_test.e
**
** Stage D (fresh-user audit, Stage C review "pre-existing issue"):
** quaidsSlutzky() on an unconstrained fit (asymmetric gamma).
**
** Before 0.8.0 quaidsSlutzky() used the closed form
**   -diag(w) + w'w + gamma + (beta'beta + beta'mu + mu'beta + 2 mu'mu) lx,
** which equals the Slutzky matrix only when gamma is symmetric: it drops
** dw/dln x * p'(gamma - gamma')/2, and it sent a possibly nonsymmetric
** matrix to eigh. It now evaluates the compensated derivative directly and
** takes the eigenvalues of its symmetric part.
**
** The reference here is independent of every production elasticity or
** Slutzky helper: the test writes its own share function (the model's
** definition: translog index, Stone-free, with the QUAIDS b(p) term) and
** takes compensated central differences, moving ln p_j by h and ln x by
** w_j h, so s = dw|comp + w w' - diag(w).
**
** Checks:
**   1. asymmetric gamma, AIDS and QUAIDS: the per-observation eigenvalues
**      equal those of the symmetric part of the finite-difference matrix;
**   2. the review's two-good example (correction -0.0075 at S[1,2]);
**   3. the printed quaidsSlutzky() table equals the table printed from the
**      finite-difference eigenvalues (this check fails on the pre-0.8.0
**      code, which printed different numbers);
**   4. symmetric gamma: the new eigenvalues equal the pre-0.8.0 closed form
**      (inlined below) to rounding, so symmetry-imposed fits print the same
**      table as before.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_slutzky_legacy_test.e
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsslutzky.src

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

/* the model's share function at one point: p 1xn log prices, x log total
   expenditure, alpha 1xn (already intcpt*b), G nxn (rows = prices) */
proc (1) = tShares(alpha, G, bet, lam, a0, isLinear, p, x);
    local ap, lx, w;
    ap = a0 + p*alpha' + .5*p*G*p';
    lx = x - ap;
    w = alpha + p*G + lx*bet;
    if not isLinear;
        w = w + (lx^2)/exp(p*bet')*lam;
    endif;
    retp(w);
endp;

/* compensated central differences, share form, rows = goods */
proc (1) = tSlutzkyFD(alpha, G, bet, lam, a0, isLinear, p, x);
    local n, h, w, dw, j, e, wp, wm;
    n = cols(p);
    h = 1e-5;
    w = tShares(alpha, G, bet, lam, a0, isLinear, p, x);
    dw = zeros(n, n);
    j = 1;
    do while j <= n;
        e = zeros(1, n);
        e[j] = h;
        wp = tShares(alpha, G, bet, lam, a0, isLinear, p + e, x + w[j]*h);
        wm = tShares(alpha, G, bet, lam, a0, isLinear, p - e, x - w[j]*h);
        dw[., j] = (wp - wm)'/(2*h);
        j = j + 1;
    endo;
    retp(dw + w'w - diagrv(eye(n), w'));
endp;

proc (1) = tEigFD(b, intcpt, prices, totexp, struct quaidsControl aCtl);
    local nint, n, alpha, G, bet, lam, va, i, s;
    nint = cols(intcpt);
    n = cols(prices);
    alpha = intcpt*b[1:nint, .];
    G = b[nint+1:nint+n, .];
    bet = b[nint+n+1, .];
    lam = 0;
    if not aCtl.linear;
        lam = b[nint+n+2, .];
    endif;
    va = zeros(rows(prices), n);
    i = 1;
    do while i <= rows(prices);
        s = tSlutzkyFD(alpha[i, .], G, bet, lam, aCtl.alpha0, aCtl.linear, prices[i, .], totexp[i]);
        va[i, .] = eigh(.5*(s + s'))';
        i = i + 1;
    endo;
    retp(va);
endp;

/* the pre-0.8.0 closed form, kept here only for the symmetric-gamma check */
proc (1) = tEigOld(b, intcpt, prices, totexp, struct quaidsControl aCtl);
    local nint, n, alpha, gama, _beta, lambda, a_p, lx, w, b_p, lx2, va, i, mu, wepc;
    nint = cols(intcpt);
    n = cols(prices);
    alpha = intcpt*b[1:nint, .];
    gama = b[nint+1:nint+n, .];
    _beta = b[nint+n+1, .];
    a_p = aCtl.alpha0 + sumc((prices.*alpha)') + .5*sumc(((prices*gama).*prices)');
    lx = totexp - a_p;
    w = alpha + prices*gama + lx*_beta;
    if not aCtl.linear;
        b_p = exp(prices*_beta');
        lambda = b[nint+n+2, .];
        lx2 = (lx^2)./b_p;
        w = w + lx2*lambda;
    endif;
    va = zeros(rows(prices), n);
    i = 1;
    do while i <= rows(prices);
        mu = 0;
        if not aCtl.linear;
            mu = lambda*lx[i]/b_p[i];
        endif;
        wepc = -diagrv(eye(n), w[i, .]') + w[i, .]'w[i, .] + gama
            + (_beta'_beta + _beta'mu + mu'_beta + 2*mu'mu)*lx[i];
        va[i, .] = eigh(wepc)';
        i = i + 1;
    endo;
    retp(va);
endp;

/* the table quaidsSlutzky() prints, from a given eigenvalue matrix */
proc (0) = tPrintTable(va);
    local omat, mask, fmt;
    print;
    "ANALYSIS OF EIGENVALUES OF SLUTZKY MATRIX";
    "from smallest to biggest";
    print;
    print chrs(45*ones(80, 1));
    print "Eigenvalue    Mean  Std Dev  Minimum     Q1      Q2"\
        "     Q3    Maximum  ";
    print chrs(45*ones(80, 1));
    omat = seqa(1, 1, cols(va))~meanc(va)~stdc(va)~minc(va)~quantile(va, .25)'
        ~quantile(va, .5)'~quantile(va, .75)'~maxc(va);
    mask = 1~1~1~1~1~1~1~1;
    let fmt[8, 3] =
        "-*.*lf" 10 0
        "*.*lf" 8 3
        "*.*lf" 8 3
        "*.*lf" 10 3
        "*.*lf" 8 3
        "*.*lf" 8 3
        "*.*lf" 8 3
        "*.*lf" 10 3;
    call printfm(omat, mask, fmt);
    print chrs(45*ones(80, 1));
    print;
endp;

proc (1) = capSlutzky(b, intcpt, prices, totexp, struct quaidsControl aCtl);
    local sa;
    screen off;
    output file = slutzky_legacy_capture.txt reset;
    call quaidsSlutzky(b, intcpt, prices, totexp, aCtl);
    output off;
    screen on;
    sa = getf("slutzky_legacy_capture.txt", 0);
    call deleteFile("slutzky_legacy_capture.txt");
    retp(sa);
endp;

proc (1) = capTable(va);
    local sa;
    screen off;
    output file = slutzky_legacy_capture.txt reset;
    call tPrintTable(va);
    output off;
    screen on;
    sa = getf("slutzky_legacy_capture.txt", 0);
    call deleteFile("slutzky_legacy_capture.txt");
    retp(sa);
endp;

struct quaidsControl aCtl;
aCtl = quaidsControlCreate();

/* ---- 1. asymmetric gamma, three goods, 40 observations ---- */
rndseed 20270101;
tobs = 40;
n = 3;
intcpt = ones(tobs, 1)~(rndu(tobs, 1) .> .5);
prices = .4*rndn(tobs, n);
totexp = 1.5 + .5*rndn(tobs, 1);
let G[3, 3] =  0.12 -0.02 -0.10
               0.06 -0.03 -0.03
              -0.09  0.08  0.01;
let alphaC[1, 3] = 0.30 0.30 0.40;
let alphaD[1, 3] = 0.02 -0.01 -0.01;
let bet[1, 3] = 0.06 -0.02 -0.04;
let lam[1, 3] = 0.015 -0.005 -0.010;

bLin = alphaC|alphaD|G|bet;
bQua = bLin|lam;

aCtl.linear = 1;
vaNew = _quaidsSlutzkyEigObs(bLin, intcpt, prices, totexp, aCtl);
vaFD = tEigFD(bLin, intcpt, prices, totexp, aCtl);
call check(maxc(maxc(abs(vaNew - vaFD))) < 1e-7, "AIDS, asymmetric gamma: eigenvalues = finite differences (max diff " $+ ftos(maxc(maxc(abs(vaNew - vaFD))), "%*.*le", 1, 2) $+ ")");
vaOldL = tEigOld(bLin, intcpt, prices, totexp, aCtl);
call check(maxc(maxc(abs(vaOldL - vaFD))) > 1e-3, "AIDS, asymmetric gamma: the pre-0.8.0 closed form differs from finite differences (max diff " $+ ftos(maxc(maxc(abs(vaOldL - vaFD))), "%*.*lf", 1, 4) $+ ")");
saNew = capSlutzky(bLin, intcpt, prices, totexp, aCtl);
saFD = capTable(vaFD);
call check(saNew $== saFD, "AIDS, asymmetric gamma: printed table = table of finite-difference eigenvalues");
call check(not(capTable(vaOldL) $== saFD), "AIDS, asymmetric gamma: the pre-0.8.0 table would differ at 3 decimals");

aCtl.linear = 0;
vaNew = _quaidsSlutzkyEigObs(bQua, intcpt, prices, totexp, aCtl);
vaFD = tEigFD(bQua, intcpt, prices, totexp, aCtl);
call check(maxc(maxc(abs(vaNew - vaFD))) < 1e-7, "QUAIDS, asymmetric gamma: eigenvalues = finite differences (max diff " $+ ftos(maxc(maxc(abs(vaNew - vaFD))), "%*.*le", 1, 2) $+ ")");
saNew = capSlutzky(bQua, intcpt, prices, totexp, aCtl);
saFD = capTable(vaFD);
call check(saNew $== saFD, "QUAIDS, asymmetric gamma: printed table = table of finite-difference eigenvalues");
call check(not(capTable(tEigOld(bQua, intcpt, prices, totexp, aCtl)) $== saFD), "QUAIDS, asymmetric gamma: the pre-0.8.0 table would differ");

/* ---- 2. the review's two-good example: ln p = (1, 0), lx = 0 ---- */
aCtl.linear = 1;
let a2[1, 2] = 0.4 0.6;
let G2[2, 2] = 0.10 -0.10
               0.05 -0.05;
let b2[1, 2] = 0.1 -0.1;
let p2[1, 2] = 1 0;
x2 = aCtl.alpha0 + p2*a2' + .5*p2*G2*p2';
s2 = tSlutzkyFD(a2, G2, b2, 0, aCtl.alpha0, 1, p2, x2);
vaNew = _quaidsSlutzkyEigObs(a2|G2|b2, 1, p2, x2, aCtl);
call check(maxc(abs(vaNew' - eigh(.5*(s2 + s2')))) < 1e-8, "two-good example: eigenvalues = finite differences");
vaOld = tEigOld(a2|G2|b2, 1, p2, x2, aCtl);
call check(maxc(abs(vaOld' - eigh(.5*(s2 + s2')))) > 1e-3, "two-good example: the pre-0.8.0 closed form differs");
/* the dropped term: dw/dln x * p'(G - G')/2, here beta' * (0, -0.075) */
wOld = -diagrv(eye(2), (a2 + p2*G2)') + (a2 + p2*G2)'(a2 + p2*G2) + G2;
dS = s2 - wOld';
call check(abs(dS[1, 2] - (-0.0075)) < 1e-8, "two-good example: S[1,2] - old[2,1] = -0.0075 (the omitted term)");

/* ---- 4. symmetric gamma: no change from the pre-0.8.0 closed form ---- */
Gs = .5*(G + G');
bLinS = alphaC|alphaD|Gs|bet;
bQuaS = bLinS|lam;
aCtl.linear = 1;
d = maxc(maxc(abs(_quaidsSlutzkyEigObs(bLinS, intcpt, prices, totexp, aCtl) - tEigOld(bLinS, intcpt, prices, totexp, aCtl))));
call check(d < 1e-12, "AIDS, symmetric gamma: equals the pre-0.8.0 closed form (max diff " $+ ftos(d, "%*.*le", 1, 2) $+ ")");
call check(capSlutzky(bLinS, intcpt, prices, totexp, aCtl) $== capTable(tEigOld(bLinS, intcpt, prices, totexp, aCtl)), "AIDS, symmetric gamma: printed table unchanged");
aCtl.linear = 0;
d = maxc(maxc(abs(_quaidsSlutzkyEigObs(bQuaS, intcpt, prices, totexp, aCtl) - tEigOld(bQuaS, intcpt, prices, totexp, aCtl))));
call check(d < 1e-12, "QUAIDS, symmetric gamma: equals the pre-0.8.0 closed form (max diff " $+ ftos(d, "%*.*le", 1, 2) $+ ")");
vaFD = tEigFD(bQuaS, intcpt, prices, totexp, aCtl);
call check(maxc(maxc(abs(_quaidsSlutzkyEigObs(bQuaS, intcpt, prices, totexp, aCtl) - vaFD))) < 1e-7, "QUAIDS, symmetric gamma: eigenvalues = finite differences");

print;
if nfail == 0;
    print "ALL " $+ ftocv(ncheck, 1, 0) $+ " CHECKS PASSED";
else;
    print "" $+ ftocv(nfail, 1, 0) $+ " CHECKS FAILED";
endif;
