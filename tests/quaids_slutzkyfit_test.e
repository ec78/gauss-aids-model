/*
** quaids_slutzkyfit_test.e
**
** Stage C (fresh-user audit U6): src/quaidsslutzkyfit.src.
**   1. Known answer: a 3-good LA-AIDS with hand-chosen parameters; the
**      Slutzky matrix written out term by term,
**      s_ij = gamma_ij + beta_i beta_j lx - delta_ij w_i + w_i w_j.
**   2. Internal consistency with quaidsElasFit()/quaidsSharesFit(): s =
**      diag(w) * epc on fitted LA-AIDS and QUAIDS systems, with and without
**      homogeneity; columns sum to zero (adding-up), rows too when
**      homogeneity is imposed, s symmetric when symmetry is imposed; s
**      equals quaidsSlutzky()'s matrix (transposed) when symmetry is
**      imposed (its formula assumes a symmetric gamma; the gap on the
**      unconstrained fits is printed).
**   3. Standard errors against an independent central-difference delta
**      method written in this file.
**   4. Sample-wide: each row equals quaidsSlutzkyFit at that observation,
**      and equals the eigenvalues of quaidsSlutzky()'s own matrix (its
**      formula, transposed); violation flags on hand-made NSD/non-NSD
**      parameters.
**   5. Stage C review fixes: the full covariance J v J' (off-diagonal
**      elements included) against central differences; zero and near-zero
**      fitted shares (finite s, SEs and sample eigenvalues, against the
**      hand formula); exogenous-mode fits (row count set by the
**      expenditure mode); rounding-sized negative variances clamped
**      consistently in v and se; the finiteness check. The error paths
**      are guard scripts in tests/guard_error_cases/.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_slutzkyfit_test.e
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
#include ../src/quaidspost.src
#include ../src/quaidsslutzkyfit.src
#include quaidsfixtures.src;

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

/* quaidsSlutzky()'s matrix at one observation, copied from its loop body */
proc (1) = oldSlutzkyAt(b, intcptRow, pricesRow, lxTot, struct quaidsControl aCtl);
    local nint, n, alpha, gama, _beta, lambda, a_p, lx, w, b_p, lx2, mu;
    nint = cols(intcptRow);
    n = cols(pricesRow);
    alpha = intcptRow*b[1:nint, .];
    gama = b[nint+1:nint+n, .];
    _beta = b[nint+n+1, .];
    a_p = aCtl.alpha0 + sumc((pricesRow.*alpha)') + .5*sumc(((pricesRow*gama).*pricesRow)');
    lx = lxTot - a_p;
    w = alpha + pricesRow*gama + lx*_beta;
    if not aCtl.linear;
        b_p = exp(pricesRow*_beta');
        lambda = b[nint+n+2, .];
        lx2 = (lx^2)./b_p;
        w = w + lx2*lambda;
        mu = lambda*lx/b_p;
    else;
        mu = 0;
    endif;
    retp(-diagrv(eye(n), w') + w'w + gama + (_beta'_beta + _beta'mu + mu'_beta + 2*mu'mu)*lx);
endp;

/* independent central-difference delta-method covariance of vec(s) */
proc (1) = centralV(b, v, ip, pp, tp, struct quaidsControl aCtl);
    local b0, jac, k, h, bp, bm, sp, sm, wp, wm;
    b0 = vec(b);
    jac = zeros(rows(pp)^2, rows(b0));
    k = 1;
    do while k <= rows(b0);
        h = 1e-6*maxc(1|abs(b0[k]));
        bp = b0;
        bp[k] = b0[k] + h;
        bm = b0;
        bm[k] = b0[k] - h;
        { sp, wp } = _quaidsSlutzkyPt(reshape(bp, cols(b), rows(b))', ip, pp, tp, aCtl);
        { sm, wm } = _quaidsSlutzkyPt(reshape(bm, cols(b), rows(b))', ip, pp, tp, aCtl);
        jac[., k] = (vec(sp) - vec(sm))/(2*h);
        k = k + 1;
    endo;
    retp(jac*v*jac');
endp;

/* hand formula for a linear system with zero gamma and beta: s = -diag(w) + w w' */
proc (1) = flatS(w);
    retp(-diagrv(eye(rows(w)), w) + w*w');
endp;

/* independent central-difference delta-method SE of vec(s) */
proc (1) = centralSE(b, v, ip, pp, tp, struct quaidsControl aCtl);
    local b0, jac, k, h, bp, bm, sp, sm, wp, wm;
    b0 = vec(b);
    jac = zeros(rows(pp)^2, rows(b0));
    k = 1;
    do while k <= rows(b0);
        h = 1e-6*maxc(1|abs(b0[k]));
        bp = b0;
        bp[k] = b0[k] + h;
        bm = b0;
        bm[k] = b0[k] - h;
        { sp, wp } = _quaidsSlutzkyPt(reshape(bp, cols(b), rows(b))', ip, pp, tp, aCtl);
        { sm, wm } = _quaidsSlutzkyPt(reshape(bm, cols(b), rows(b))', ip, pp, tp, aCtl);
        jac[., k] = (vec(sp) - vec(sm))/(2*h);
        k = k + 1;
    endo;
    retp(reshape(sqrt(diag(jac*v*jac')), rows(pp), rows(pp))');
endp;

struct quaidsControl aCtl, aCtlH, aCtlQ, aCtlQH, aC;

/* --- 1. known answer --- */
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
aCtl = quaidsSetHomogeneity(aCtl, 0);
g = { -.10 .04 .06, .04 -.08 .04, .06 .04 -.10 };
be = { .05 -.02 -.03 };
al = { .30 .30 .40 };
bh = al | g | be | zeros(1, 3);   // IV layout: a u row (ignored)
ip = 1;
pp = { .1, -.2, .05 };
tp = 2.5;
a_p = aCtl.alpha0 + al*pp + .5*pp'g*pp;
lx = tp - a_p;
wh = al' + g'pp + be'lx;
sh = zeros(3, 3);
i = 1;
do while i <= 3;
    j = 1;
    do while j <= 3;
        sh[i, j] = g[j, i] + be[i]*be[j]*lx - (i == j)*wh[i] + wh[i]*wh[j];
        j = j + 1;
    endo;
    i = i + 1;
endo;
vh = .0001*eye(rows(bh)*3);
sOut = quaidsSlutzkyFit(bh, vh, ip, pp, tp, aCtl);
call check(maxAbs(sOut.s, sh) < 1e-14, "known answer: 3-good LA-AIDS Slutzky matrix term by term");
call check(maxAbs(sOut.shares, wh) < 1e-14, "known answer: fitted shares");
call check(maxAbs(sumc(sOut.s), zeros(3, 1)) < 1e-14 and maxAbs(sumc(sOut.s'), zeros(3, 1)) < 1e-14,
    "known answer: rows and columns sum to zero (adding-up, homogeneity, symmetry hold by construction)");
call check(sOut.nsd == 1 and abs(sOut.eigval[3]) < 1e-12 and sOut.eigval[1] < 0, "known answer: NSD, one zero eigenvalue");
call check(maxAbs(sOut.eigval, sortc(eigh((sh + sh')/2), 1)) < 1e-14, "known answer: eigenvalues of the symmetric part, ascending");
call check(maxAbs(sOut.se, centralSE(bh, vh, ip, pp, tp, aCtl)) < 1e-6, "known answer: SE == central-difference delta method");
call check(abs(sOut.se[2, 3] - sqrt(sOut.v[(3-1)*3 + 2, (3-1)*3 + 2])) < 1e-15, "known answer: se[i,j] = sqrt(v) at vec position (j-1)n+i");
vC = centralV(bh, vh, ip, pp, tp, aCtl);
call check(maxAbs(sOut.v, vC) < 1e-6*maxc(maxc(abs(vC))), "known answer: full J v J' (off-diagonal included) == central differences");
call check(maxAbs(sOut.se^2, reshape(diag(sOut.v), 3, 3)') < 1e-18, "known answer: se^2 == diag(v) exactly (consistent)");
call printQuaidsSlutzky(sOut);

gBad = g;
gBad[1, 1] = .5;
gBad[2, 2] = .5;
sBad = quaidsSlutzkyFit(al | gBad | be | zeros(1, 3), vh, ip, pp, tp, aCtl);
call check(sBad.nsd == 0 and sBad.maxEig > 0, "known answer: positive own-price gammas give a non-NSD matrix");
call printQuaidsSlutzky(sBad);

/* --- 2. fitted systems: consistency with quaidsElasFit / quaidsSharesFit --- */
{ w, intcpt, prices, totexp, instr, trueParams } = _quaidsSyntheticDGP(1000, 204, 1, 1);
aCtlH = quaidsSetHomogeneity(aCtl, 1);
aCtlQ = quaidsControlCreate();
aCtlQ.linear = 0;
aCtlQ.maxiter = 100;
aCtlQ.err = .0001;
aCtlQ = quaidsSetHomogeneity(aCtlQ, 0);
aCtlQH = quaidsSetHomogeneity(aCtlQ, 1);

names = "LA-AIDS unconstrained" $| "LA-AIDS homogeneity+symmetry" $| "QUAIDS unconstrained" $| "QUAIDS homogeneity+symmetry";
c = 1;
do while c <= 4;
    if c == 1;
        aC = aCtl;
    elseif c == 2;
        aC = aCtlH;
    elseif c == 3;
        aC = aCtlQ;
    else;
        aC = aCtlQH;
    endif;
    qOut = quaidsFit(w, intcpt, prices, totexp, instr, aC);
    call check(qOut.converged == 1, names[c] $+ ": fit converged");
    { ip, pp, tp } = quaidsEvalPoint(qOut, prices, totexp);
    sOut = quaidsSlutzkyFit(qOut.bestB, qOut.bestV, ip, pp, tp, aC);
    eo = quaidsElasFit(qOut.bestB, qOut.bestV, ip, pp, tp, aC);
    so = quaidsSharesFit(qOut.bestB, qOut.bestV, ip, pp, tp, aC);
    sc = maxc(1|maxc(maxc(abs(sOut.s))));
    call check(maxAbs(sOut.s, diagrv(eye(5), so.w)*eo.epc) < 1e-10*sc, names[c] $+ ": s == diag(w) * epc (quaidsElasFit)");
    call check(maxAbs(sOut.shares, so.w) < 1e-12, names[c] $+ ": shares == quaidsSharesFit");
    call check(maxAbs(sumc(sOut.s), zeros(5, 1)) < 1e-10*sc, names[c] $+ ": columns sum to zero (adding-up)");
    gap = maxAbs(sOut.s, oldSlutzkyAt(qOut.bestB, ip', pp', tp, aC)');
    if c == 2 or c == 4;
        call check(gap < 1e-10*sc, names[c] $+ ": s == quaidsSlutzky()'s matrix transposed (symmetric gamma)");
    else;
        print "" $+ names[c] $+ ": largest gap to quaidsSlutzky()'s symmetric-gamma formula = " $+ ftos(gap, "%*.*lf", 1, 6);
        call check(qOut.homogeneous == 0, names[c] $+ ": fit is unconstrained");
    endif;
    if c == 2 or c == 4;
        call check(maxAbs(sumc(sOut.s'), zeros(5, 1)) < 1e-10*sc, names[c] $+ ": rows sum to zero (homogeneity)");
        call check(maxAbs(sOut.s, sOut.s') < 1e-10*sc, names[c] $+ ": symmetric (symmetry imposed)");
    endif;
    seC = centralSE(qOut.bestB, qOut.bestV, ip, pp, tp, aC);
    call check(maxAbs(sOut.se, seC) < 1e-4*maxc(1e-3|maxc(maxc(seC))), names[c] $+ ": SE == central-difference delta method");
    vC = centralV(qOut.bestB, qOut.bestV, ip, pp, tp, aC);
    call check(maxAbs(sOut.v, vC) < 1e-4*maxc(1e-6|maxc(maxc(abs(vC)))), names[c] $+ ": full J v J' (off-diagonal included) == central differences");
    call check(maxAbs(sOut.se^2, reshape(diag(sOut.v), 5, 5)') < 1e-15*maxc(1|maxc(diag(sOut.v))), names[c] $+ ": se^2 == diag(v) (consistent)");

    /* --- 4. sample-wide --- */
    ss = quaidsSlutzkySampleFit(qOut.bestB, qOut.intcptFull, prices, totexp, aC);
    i = 37;
    s1 = quaidsSlutzkyFit(qOut.bestB, qOut.bestV, qOut.intcptFull[i, .]', prices[i, .]', totexp[i], aC);
    call check(maxAbs(ss.eigval[i, .]', s1.eigval) < 1e-12*sc and ss.violates[i] == (1 - s1.nsd),
        names[c] $+ ": sample row 37 == quaidsSlutzkyFit at observation 37");
    if c == 2 or c == 4;
        oe = sortc(eigh(oldSlutzkyAt(qOut.bestB, qOut.intcptFull[i, .], prices[i, .], totexp[i], aC)), 1);
        call check(maxAbs(ss.eigval[i, .]', oe) < 1e-10*sc, names[c] $+ ": sample eigenvalues == eigh of quaidsSlutzky()'s matrix (symmetric)");
    endif;
    call check(ss.nobs == 1000 and ss.nViolate == sumc(ss.violates) and ss.shareViolate == ss.nViolate/1000
        and maxAbs(ss.maxEig, ss.eigval[., 5]) == 0, names[c] $+ ": sample counts and largest eigenvalues consistent");
    print "" $+ names[c] $+ ": share of observations violating NSD = " $+ ftos(ss.shareViolate, "%*.*lf", 1, 4);
    c = c + 1;
endo;

/* hand-made sample: NSD parameters never violate, the bad ones always do at these points */
pS = { .1 -.2 .05, 0 0 0, -.1 .1 .2 };
tS = { 2.5, 2.0, 3.0 };
iS = ones(3, 1);
ssG = quaidsSlutzkySampleFit(bh, iS, pS, tS, aCtl);
ssB = quaidsSlutzkySampleFit(al | gBad | be | zeros(1, 3), iS, pS, tS, aCtl);
call check(ssG.nViolate == 0 and ssB.nViolate == 3 and ssB.shareViolate == 1, "sample: violation flags on hand-made parameters");

/* --- 5a. zero and near-zero fitted shares --- */
vz = .0001*eye(6*3);
pp3 = { .1, -.2, .05 };
tp3 = 2.5;
c = 1;
do while c <= 2;
    if c == 1;
        alz = { 0 .5 .5 };
        lab = "zero share";
    else;
        alz = { 1e-12 .5 .5 };
        alz[2] = .5 - .5e-12;
        alz[3] = .5 - .5e-12;
        lab = "near-zero share (1e-12)";
    endif;
    bz = alz | zeros(3, 3) | zeros(1, 3) | zeros(1, 3);
    sZ = quaidsSlutzkyFit(bz, vz, 1, pp3, tp3, aCtl);
    call check(_quaidsSlutzkyFinite(sZ.s) and _quaidsSlutzkyFinite(sZ.se) and _quaidsSlutzkyFinite(sZ.eigval),
        lab $+ ": s, se and eigenvalues finite");
    call check(maxAbs(sZ.s, flatS(alz')) < 1e-15 and maxAbs(sZ.shares, alz') < 1e-15, lab $+ ": s == -diag(w) + w w' (hand formula)");
    call check(maxAbs(sZ.eigval, sortc(eigh(flatS(alz')), 1)) < 1e-14, lab $+ ": eigenvalues == eigh of the hand matrix");
    vC = centralV(bz, vz, 1, pp3, tp3, aCtl);
    call check(maxAbs(sZ.v, vC) < 1e-6*maxc(maxc(abs(vC))), lab $+ ": full J v J' == central differences");
    ssZ = quaidsSlutzkySampleFit(bz, iS, pS, tS, aCtl);
    call check(_quaidsSlutzkyFinite(ssZ.eigval) and maxAbs(ssZ.eigval[2, .]', sortc(eigh(flatS(alz')), 1)) < 1e-14
        and ssZ.nViolate == 0, lab $+ ": sample eigenvalues finite and == the hand matrix, no violation");
    c = c + 1;
endo;

/* --- 5b. exogenous-mode fits: no u row; the row count follows the mode --- */
aCx = quaidsSetExpenditureMode(aCtlH, "exogenous");
qX = quaidsFit(w, intcpt, prices, totexp, instr, aCx);
call check(qX.nu == 0 and rows(qX.bestB) == 1 + qX.nint + 5 + 1 and qX.nint == 1, "exogenous: bestB has no u row (k rows), one shifter");
{ ip, pp, tp } = quaidsEvalPoint(qX, prices, totexp);
sX = quaidsSlutzkyFit(qX.bestB, qX.bestV, ip, pp, tp, aCx);
eo = quaidsElasFit(qX.bestB, qX.bestV, ip, pp, tp, aCx);
so = quaidsSharesFit(qX.bestB, qX.bestV, ip, pp, tp, aCx);
sc = maxc(1|maxc(maxc(abs(sX.s))));
call check(maxAbs(sX.s, diagrv(eye(5), so.w)*eo.epc) < 1e-10*sc, "exogenous: s == diag(w) * epc at the correct point");
ssX = quaidsSlutzkySampleFit(qX.bestB, qX.intcptFull, prices, totexp, aCx);
call check(ssX.nobs == rows(prices) and _quaidsSlutzkyFinite(ssX.eigval), "exogenous: sample fit on qOut.intcptFull");
call check(_quaidsSlutzkyRowsB(2, 5, aCx, "t") == 8 and _quaidsSlutzkyRowsB(2, 5, aCtlH, "t") == 9
    and _quaidsSlutzkyRowsB(2, 5, aCtlQH, "t") == 10, "layout: expected rows of b follow the expenditure mode and the model");

/* --- 5c. rounding-sized negative variance: accepted, clamped consistently --- */
vr = vh;
vr[1, 1] = -1e-14*vh[1, 1];
sR = quaidsSlutzkyFit(bh, vr, 1, pp3, tp3, aCtl);
call check(minc(diag(sR.v)) >= 0 and maxAbs(sR.se^2, reshape(diag(sR.v), 3, 3)') < 1e-18,
    "variance: rounding-sized negative input accepted; v and se agree, no negative variance");

/* --- 5d. finiteness check used by the guards --- */
call check(_quaidsSlutzkyFinite(1) and not _quaidsSlutzkyFinite(__INFp) and not _quaidsSlutzkyFinite(-__INFp)
    and not _quaidsSlutzkyFinite(__INFp - __INFp) and not _quaidsSlutzkyFinite(miss(0, 0)) and not _quaidsSlutzkyFinite(1|__INFp),
    "finite: rejects inf, -inf, NaN and missing");

print;
print "-----------------------------------------------------------";
if nfail == 0;
    print ftos(ncheck, "SLUTZKY FIT TEST: ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print ftos(nfail, "SLUTZKY FIT TEST: %*.*lf CHECKS FAILED", 1, 0);
endif;
print "-----------------------------------------------------------";
