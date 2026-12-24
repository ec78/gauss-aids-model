/*
** quaidsdirectcov_test.e
**
** Tests for the PRIVATE covariance prototype quaidsdirectcov.src
** (_quaidsSymMvpCov), A1 covariance protocol stage P2
** (dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md draft v2.3, merged to master
** in 8fc4eb9 (PR #27), sections 3, 4, 7.2, 12).
** Two datasets (cov_reference/cov_datasets.src): Blanciforti86 (n = 4,
** T = 32, no shifter; called exactly as quaidsdirectmvp_test.e block
** "real", protocol F22) and catalogue design D01, seed 5 (n = 5,
** T = 3000, one shifter). Tolerances are the mixed form of section 3.7.
** Checks, per dataset:
**   1. inputs: the fit reproduces the exported bRaw, u-hat and data bit
**      for bit (so the committed replica outputs belong to this
**      estimate); the call leaves mOut unchanged; (2f) Z check of section
**      3.1, max |x - Z*pi - mOut.u| <= 1e-12 with pi recomputed by the
**      normal equations, the route of _quaidsIVFirstStage (a QR/lstsq
**      solve leaves about 2.6e-11 on Blanciforti86, because mOut.u itself
**      carries the normal equations' rounding; v2.3 reports such an
**      independent recompute, here olsqr, as INFO only); -ln det(Sigma) reproduces
**      mOut.crit; bFull recovered from theta; availability flags;
**      determinism.
**   2. (protocol 12 P2 test 1) the DIFFERENT-AGENT replica,
**      cov_reference/independent/ (written by the P2 reviewer; all
**      analytic, Newey-McFadden form; README.md there): every V within
**      Frobenius 1e-6, every SE of vec(bFull) and of the elasticities
**      rtol 1e-6, atol 1e-12, elasticities 1e-10.
**      Second check (not the protocol's test 1): the implementer's own
**      replica cov_reference/sym_cov_reference.py, same tolerances on
**      V_full and the elasticity SEs.
**   3. (test 2) internal identities:
**      (a) v2.2: the brute-force stacked-GMM sandwich from central
**      differences of [g; h] in (theta, pi), J held at the ANALYTIC
**      Jacobian and Sigma at the estimate (no finite-difference Jacobian
**      in the reference), step 1e-3*max(1, |p_j|); the assembly fed the
**      analytic Jacobian equals it entrywise (rtol 1e-6, atol 1e-12), and
**      the proc's V_SW equals it in Frobenius norm (1e-6), HC and CR (its
**      SEs entrywise at rtol 1e-6 printed as INFO, v2.3); the
**      exact-Hessian sandwich is printed as INFO (descriptive);
**      (b) V_SW == NV exactly with rho set to 0 (no first stage: the
**      ordinary sandwich); (c) one observation per cluster: CR = HC times
**      c_CR/c_HC; (e) frozen central-difference Jacobian vs analytic
**      (v2.2: rtol 1e-6, atol 1e-8), elasticity gradient vs central
**      differences (rtol 1e-6, atol 1e-10); plus IG = A^-1/T, restrictions
**      exact in V_full, elasticity aggregation identities at P0.
**   4. (test 2d) H1 equals the shipped quaidsRobustFit() (HC1 and CR1) on a
**      shipped iterated-AIDS fit of Blanciforti86 (rtol 1e-10).
**   5. availability-flag failure paths (section 3.7): _quaidsSymCovInv
**      returns missing on a non-PD matrix and on one with a missing value;
**      _quaidsSymCovValid returns 0 on a negative diagonal, a missing value
**      and an Inf, 1 on a valid matrix.
** Refusals: guard_error_cases/directlm_cov_*.e (runner).
** No covariance-study seed (A1 blocks 90-96,000,000) is used.
**
** Run with the repository's tests/ directory as the working directory:
**   tgauss -b -x ../dev/prototypes/aids_direct_lm/quaidsdirectcov_test.e
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidsrobust.src;
#include ../dev/prototypes/aids_direct_lm/quaidsdirect.src;
#include ../dev/prototypes/aids_direct_lm/quaidsdirectsym.src;
#include ../dev/prototypes/aids_direct_lm/quaidsdirectmvp.src;
#include ../dev/prototypes/aids_direct_lm/quaidsdirectcov.src;
#include ../dev/prototypes/aids_direct_lm/cov_reference/cov_datasets.src;
#include quaidsfixtures.src;
#include quaidsdgp.src;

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

proc (1) = sameMat(a, b);
    if rows(a) /= rows(b) or cols(a) /= cols(b);
        retp(0);
    endif;
    retp(missrv(a, -1e300) == missrv(b, -1e300));
endp;

/* normwise relative difference max|a-b| / max|b| */
proc (1) = relDiff(a, b);
    local den;
    if rows(a) /= rows(b) or cols(a) /= cols(b) or ismiss(a) or ismiss(b);
        retp(1e300);
    endif;
    den = maxc(maxc(abs(b)));
    if den == 0;
        den = 1;
    endif;
    retp(maxc(maxc(abs(a - b)))/den);
endp;

/* elementwise relative difference with a floor */
proc (1) = relElem(a, b, fl);
    if rows(a) /= rows(b) or cols(a) /= cols(b) or ismiss(a) or ismiss(b);
        retp(1e300);
    endif;
    retp(maxc(maxc(abs(a - b)./maxr(abs(b), fl))));
endp;

proc (1) = maxr(a, b);
    retp(a.*(a .>= b) + b.*(a .< b));
endp;

/*
** Analytic Jacobian d f / d theta' ((T*n1) x kS, rows stacked by
** equation), written independently of the frozen finite differences:
** f_ti = X_t bRaw[.,i], X = [intcptFull, relP, x - P(theta), u],
** P = p_n + sum_c alpha_c(t) relP_c + .5 relP' Gamma relP.
*/
proc (1) = anaJac(bRaw, intcptFull, prices, totexp, u, tm);
    local nobs, n, n1, nI, ng, relP, pidx, lx, x, beta, dP, jfull, i, c, r, rr;

    nobs = rows(prices);
    n = cols(prices);
    n1 = n-1;
    nI = cols(intcptFull);
    ng = nI+n1+2;
    relP = prices[., 1:n1] - prices[., n];
    pidx = prices[., n] + sumc(((intcptFull*bRaw[1:nI, .]).*relP)')
        + .5*sumc(((relP*bRaw[nI+1:nI+n1, .]).*relP)');
    lx = totexp - pidx;
    x = intcptFull~relP~lx~u;
    beta = bRaw[nI+n1+1, .];
    dP = zeros(nobs, ng*n1);
    c = 1;
    do while c <= n1;
        r = 1;
        do while r <= nI;
            dP[., (c-1)*ng+r] = intcptFull[., r].*relP[., c];
            r = r+1;
        endo;
        r = 1;
        do while r <= n1;
            dP[., (c-1)*ng+nI+r] = .5*relP[., r].*relP[., c];
            r = r+1;
        endo;
        c = c+1;
    endo;
    jfull = zeros(nobs*n1, ng*n1);
    i = 1;
    do while i <= n1;
        rr = seqa((i-1)*nobs+1, 1, nobs);
        jfull[rr, (i-1)*ng+1:i*ng] = x;
        jfull[rr, .] = jfull[rr, .] - beta[i]*dP;
        i = i+1;
    endo;
    retp(jfull*tm);
endp;

/* cluster sums of the rows of m by an explicit loop over labels */
proc (1) = clusterOuter(m, clusterId);
    local un, s, g, blk;
    if rows(clusterId)*cols(clusterId) == 1;
        retp(m'm);
    endif;
    un = unique(clusterId, 1);
    s = zeros(cols(m), cols(m));
    g = 1;
    do while g <= rows(un);
        blk = sumc(selif(m, clusterId .== un[g]));
        s = s + blk*blk';
        g = g+1;
    endo;
    retp(s);
endp;

/* stacked moments m_t = [J_t' Sinv e_t(theta, pi); z_t u_t(pi)],
   u_t(pi) = u-hat_t - z_t'(pi - pi-hat). Sinv held at the estimate. J held
   at the estimate (j0, protocol 12 P2 test 2a) when exact = 0; when
   exact = 1, J is the frozen Jacobian re-evaluated at (theta, u(pi)) (the
   exact-Hessian sandwich, descriptive only). */
proc (1) = stackMom(th, piV, pi0, u0, j0, sInv, w, intcptFull, prices, totexp, z, struct quaidsControl aCtl, idx, ng, n1, scaleSym, exact);
    local nobs, uu, raw, ee, eS, gm, i, jj;
    nobs = rows(w);
    uu = u0 - z*(piV - pi0);
    raw = _quaidsDirectSymRaw(th, idx, ng, n1);
    ee = _quaidsDirectResid(w, raw~zeros(ng, 1), intcptFull, prices, totexp, uu, aCtl);
    ee = ee[., 1:n1];
    eS = ee*sInv;
    jj = j0;
    if exact;
        jj = _quaidsDirectSymJacobian(th./scaleSym, 1e-6, w, intcptFull, prices, totexp, uu, aCtl, ng, n1, scaleSym, idx)./scaleSym';
    endif;
    gm = zeros(nobs, rows(th));
    i = 1;
    do while i <= n1;
        gm = gm + eS[., i].*jj[(i-1)*nobs+1:i*nobs, .];
        i = i+1;
    endo;
    retp(gm~(z.*uu));
endp;

/* brute-force stacked-GMM sandwich (theta block): G by central
   differences of the mean stacked moments in (theta, pi), V = cc G^-1 S
   G^-T / T^2. With J held fixed the moments are polynomials of degree 2
   in (theta, pi) (e_t is; section 3.7), so a central difference is exact
   for any step and only rounding remains: the step 1e-3*max(1, |par_j|)
   keeps that rounding below the 1e-6/1e-12 tolerance, which h = 1e-6 does
   not on Blanciforti86. (With J differenced too, exact = 1, the step
   matters only at second order; descriptive output only.) */
proc (1) = stackV(struct _quaidsSymCovOut cO, struct _quaidsSymMvpOut mO, w, prices, totexp, instr, struct quaidsControl aCtl, clusterId, cc, exact, j0);
    local nobs, n, n1, ng, idx, intcptFull, pr, z, ee, sInv, par, kS, kk,
        gm, j, hj, up, dn, mUp, mDn, m0, gi, s, v;
    nobs = rows(w);
    n = cols(prices);
    n1 = n-1;
    ng = mO.ng;
    idx = _quaidsDirectSymIndex(ng, n1);
    intcptFull = mO.intcptFull;
    pr = prices;
    pr[., 1:n1] = prices[., 1:n1] - prices[., n];
    z = intcptFull~pr~instr;
    ee = _quaidsDirectResid(w, mO.bRaw~zeros(ng, 1), intcptFull, prices, totexp, mO.u, aCtl);
    ee = ee[., 1:n1];
    sInv = inv(ee'ee/nobs);
    kS = rows(cO.theta);
    par = cO.theta|cO.piHat;
    kk = rows(par);
    gm = zeros(kk, kk);
    j = 1;
    do while j <= kk;
        hj = 1e-3*maxc(1|abs(par[j]));
        up = par;
        dn = par;
        up[j] = up[j] + hj;
        dn[j] = dn[j] - hj;
        mUp = stackMom(up[1:kS], up[kS+1:kk], cO.piHat, mO.u, j0, sInv, w, intcptFull, prices, totexp, z, aCtl, idx, ng, n1, cO.scaleSym, exact);
        mDn = stackMom(dn[1:kS], dn[kS+1:kk], cO.piHat, mO.u, j0, sInv, w, intcptFull, prices, totexp, z, aCtl, idx, ng, n1, cO.scaleSym, exact);
        gm[., j] = (meanc(mUp) - meanc(mDn))/(2*hj);
        j = j+1;
    endo;
    m0 = stackMom(cO.theta, cO.piHat, cO.piHat, mO.u, j0, sInv, w, intcptFull, prices, totexp, z, aCtl, idx, ng, n1, cO.scaleSym, 0);
    gi = inv(gm);
    s = clusterOuter(m0, clusterId);
    v = cc*gi*s*gi'/(nobs^2);
    retp(v[1:kS, 1:kS]);
endp;

/* mixed tolerance of protocol 3.7: 1 when every entry has
   |a - b| <= rtol*max(|a|, |b|) + atol */
proc (1) = mixOk(a, b, rtol, atol);
    if rows(a) /= rows(b) or cols(a) /= cols(b) or ismiss(a) or ismiss(b);
        retp(0);
    endif;
    retp(abs(a - b) <= rtol*maxr(abs(a), abs(b)) + atol);
endp;

/* worst entry of |a - b| / (rtol*max(|a|,|b|) + atol): <= 1 passes */
proc (1) = mixWorst(a, b, rtol, atol);
    if rows(a) /= rows(b) or cols(a) /= cols(b) or ismiss(a) or ismiss(b);
        retp(1e300);
    endif;
    retp(maxc(maxc(abs(a - b)./(rtol*maxr(abs(a), abs(b)) + atol))));
endp;

/* Frobenius relative difference ||a - b||_F / ||b||_F */
proc (1) = frobRel(a, b);
    if rows(a) /= rows(b) or cols(a) /= cols(b) or ismiss(a) or ismiss(b);
        retp(1e300);
    endif;
    retp(sqrt(sumc(vec((a - b).^2)))/sqrt(sumc(vec(b.^2))));
endp;

proc (1) = tauOf(th, idx, ng, n1, nIntFull);
    local tau, gr, wv, eta, unc, comp;
    { tau, gr, wv, eta, unc, comp } = _quaidsSymCovElas(_quaidsDirectFull(_quaidsDirectSymRaw(th, idx, ng, n1), nIntFull), nIntFull, 1);
    retp(tau);
endp;

proc (1) = methodV(struct _quaidsSymCovOut cO, k);
    if k == 1; retp(cO.vSW); endif;
    if k == 2; retp(cO.vSWCR); endif;
    if k == 3; retp(cO.vNV); endif;
    if k == 4; retp(cO.vNVCR); endif;
    if k == 5; retp(cO.vIG); endif;
    if k == 6; retp(cO.vH1); endif;
    retp(cO.vH1CR);
endp;

struct quaidsControl aCtl;
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.homogenous = 1;
struct _quaidsSymMvpOut mZ;
refDir = "../dev/prototypes/aids_direct_lm/cov_reference/";

ds = 1;
do while ds <= 2;
    { name, w, intcpt, prices, totexp, instr, clu } = _covDataset(ds);
    lab = name $+ ": ";
    nobs = rows(w);
    n = cols(w);
    n1 = n-1;

    mOut = _quaidsSymMvpFit(w, intcpt, prices, totexp, instr, aCtl);
    check(mOut.ok == 1, lab $+ "MVP returns an estimate");
    ng = mOut.ng;
    nIntFull = mOut.nIntFull;
    idx = _quaidsDirectSymIndex(ng, n1);
    bRawCopy = mOut.bRaw;
    bFullCopy = mOut.bFull;

    /* ---- 1. inputs ---- */
    bRef = csvReadM(refDir $+ "cov_input_" $+ name $+ "_braw.csv", 2);
    check(sameMat(bRef, mOut.bRaw), lab $+ "fit reproduces the exported bRaw bit for bit (Python input is current)");
    dRef = csvReadM(refDir $+ "cov_input_" $+ name $+ "_data.csv", 2);
    if rows(intcpt)*cols(intcpt) == 1;
        dNow = w~prices~totexp~instr~clu;
    else;
        dNow = w~prices~totexp~instr~intcpt~clu;
    endif;
    check(sameMat(dRef, dNow), lab $+ "exported data equal the dataset bit for bit");
    uRef = csvReadM(refDir $+ "cov_input_" $+ name $+ "_uhat.csv", 2);
    check(sameMat(uRef, mOut.u), lab $+ "exported u-hat equals mOut.u bit for bit");

    cH = _quaidsSymMvpCov(mOut, w, intcpt, prices, totexp, instr, aCtl, 0);
    cC = _quaidsSymMvpCov(mOut, w, intcpt, prices, totexp, instr, aCtl, clu);
    check(sameMat(mOut.bRaw, bRawCopy) and sameMat(mOut.bFull, bFullCopy), lab $+ "covariance call leaves the MVP estimate unchanged");
    zT = mOut.intcptFull~(prices[., 1:n1] - prices[., n])~prices[., n]~instr;
    piT = invpd(zT'zT)*(zT'totexp);
    zErr = maxc(abs(totexp - zT*piT - mOut.u));
    check(zErr <= 1e-12, lab $+ "(f) Z check (3.1), pi by the normal equations of _quaidsIVFirstStage: max |x - Z*pi - mOut.u| = " $+ ftos(zErr, "%*.*le", 1, 2) $+ " <= 1e-12");
    eC = _quaidsDirectResid(w, mOut.bRaw~zeros(ng, 1), mOut.intcptFull, prices, totexp, mOut.u, aCtl);
    eC = eC[., 1:n1];
    cErr = abs(-ln(det(eC'eC/nobs)) - mOut.crit);
    print "INFO  " $+ lab $+ "Z check by an independent solve (olsqr), v2.3 INFO only: max |x - Z*pi - mOut.u| = " $+ ftos(maxc(abs(totexp - zT*olsqr(totexp, zT) - mOut.u)), "%*.*le", 1, 2);
    check(cErr <= 1e-10*maxc(1|abs(mOut.crit)) and cH.critDiff <= 1e-10*maxc(1|abs(mOut.crit)), lab $+ "-ln det(Sigma) at bRaw reproduces mOut.crit (" $+ ftos(cErr, "%*.*le", 1, 2) $+ ")");
    check(cH.uMaxDiff <= 1e-12 and cC.uMaxDiff <= 1e-12, lab $+ "the proc's own Z check <= 1e-12");
    check(cH.bFullErr <= 1e-14, lab $+ "bFull = M*T*theta + m0 reproduces mOut.bFull (1e-14)");
    check(cH.swAvailHC == 1 and cH.swAvailCR == 0 and cH.swAvailable == 1, lab $+ "flags, not clustered: swAvailHC 1, swAvailCR 0, swAvailable = HC");
    check(cC.swAvailHC == 1 and cC.swAvailCR == 1 and cC.swAvailable == 1, lab $+ "flags, clustered: swAvailHC 1, swAvailCR 1, swAvailable = CR");
    check(scalmiss(cH.vSWCR) and scalmiss(cH.vNVCR) and scalmiss(cH.vH1CR) and ismiss(cH.seFull[., 2]), lab $+ "cluster forms missing when clusterId = 0");
    check(sameMat(cH.vSW, cC.vSW) and sameMat(cH.vNV, cC.vNV) and sameMat(cH.vH1, cC.vH1), lab $+ "HC forms do not depend on clusterId");
    check(cC.nClusters == rows(unique(clu, 1)) and cH.nClusters == nobs, lab $+ "cluster counts");
    check(abs(cC.cHC - nobs/(nobs-ng)) == 0 and abs(cC.cCR - (cC.nClusters/(cC.nClusters-1))*((nobs-1)/(nobs-ng))) == 0, lab $+ "small-sample factors c_HC and c_CR");
    c2 = _quaidsSymMvpCov(mOut, w, intcpt, prices, totexp, instr, aCtl, clu);
    check(sameMat(c2.vSW, cC.vSW) and sameMat(c2.vSWCR, cC.vSWCR) and sameMat(c2.seElas, cC.seElas), lab $+ "deterministic (bitwise on a repeat call)");

    /* ---- 2. protocol test 1: the different-agent (reviewer) replica ---- */
    fmap = cC.mMap*cC.tMap;
    nF = rows(fmap);
    ip = csvReadM(refDir $+ "independent/cov_independent_" $+ name $+ ".csv", 2);
    k = 1;
    do while k <= 7;
        vk = methodV(cC, k);
        sel = selif(ip, ip[., 1] .== 1 .and ip[., 2] .== k);
        vp = zeros(cC.kS, cC.kS);
        r = 1;
        do while r <= rows(sel);
            vp[sel[r, 3], sel[r, 4]] = sel[r, 5];
            r = r+1;
        endo;
        fr = frobRel(vp, vk);
        check(fr <= 1e-6, lab $+ "independent replica (test 1): V method " $+ ftos(k, "%*.*lf", 1, 0) $+ ", Frobenius rel " $+ ftos(fr, "%*.*le", 1, 2) $+ " <= 1e-6");
        sel = selif(ip, ip[., 1] .== 3 .and ip[., 2] .== k);
        mw = mixWorst(cC.seElas[., k], sel[., 5], 1e-6, 1e-12);
        sel = selif(ip, ip[., 1] .== 4 .and ip[., 2] .== k);
        mw2 = mixWorst(cC.seFull[., k], sel[., 5], 1e-6, 1e-12);
        check(mw <= 1 and mw2 <= 1, lab $+ "independent replica (test 1): SEs of bFull and elasticities, method " $+ ftos(k, "%*.*lf", 1, 0) $+ " (rtol 1e-6, atol 1e-12; worst/bound " $+ ftos(maxc(mw|mw2), "%*.*le", 1, 2) $+ ")");
        k = k+1;
    endo;
    sel = selif(ip, ip[., 1] .== 2);
    check(relElem(cC.elasVec, sel[., 5], 1) <= 1e-10, lab $+ "independent replica (test 1): elasticities at P0 (1e-10)");

    /* ---- second check: the implementer's own replica (not test 1) ---- */
    py = csvReadM(refDir $+ "cov_python_" $+ name $+ ".csv", 2);
    k = 1;
    do while k <= 7;
        vk = methodV(cC, k);
        vf = fmap*vk*fmap';
        sel = selif(py, py[., 1] .== 1 .and py[., 2] .== k);
        vp = zeros(nF, nF);
        r = 1;
        do while r <= rows(sel);
            vp[sel[r, 3], sel[r, 4]] = sel[r, 5];
            vp[sel[r, 4], sel[r, 3]] = sel[r, 5];
            r = r+1;
        endo;
        fr = frobRel(vp, vf);
        check(fr <= 1e-6, lab $+ "implementer replica: V_full method " $+ ftos(k, "%*.*lf", 1, 0) $+ ", Frobenius rel " $+ ftos(fr, "%*.*le", 1, 2) $+ " <= 1e-6");
        sel = selif(py, py[., 1] .== 3 .and py[., 2] .== k);
        mw = mixWorst(cC.seElas[., k], sel[., 5], 1e-6, 1e-12);
        check(mw <= 1, lab $+ "implementer replica: elasticity SEs method " $+ ftos(k, "%*.*lf", 1, 0) $+ " (rtol 1e-6, atol 1e-12; worst/bound " $+ ftos(mw, "%*.*le", 1, 2) $+ ")");
        k = k+1;
    endo;
    sel = selif(py, py[., 1] .== 2);
    check(relElem(cC.elasVec, sel[., 5], 1) <= 1e-10, lab $+ "implementer replica: elasticities at P0 (1e-10)");

    /* ---- 3. internal identities ---- */
    /* (e) frozen central-difference residual Jacobian (in theta, as the
       proc uses it) vs the analytic fitted-value Jacobian: J_resid = -J_f.
       v2.2: rtol 1e-6, atol 1e-8 (the h = 1e-6 rounding floor is about
       4e-9 on Blanciforti86, where scaleSym = 0.05). */
    jAna = anaJac(mOut.bRaw, mOut.intcptFull, prices, totexp, mOut.u, cH.tMap);
    mw = mixWorst(cH.jac, -jAna, 1e-6, 1e-8);
    jAbs = maxc(maxc(abs(cH.jac + jAna)));
    check(mw <= 1, lab $+ "(e) frozen Jacobian vs analytic (rtol 1e-6, atol 1e-8; worst/bound " $+ ftos(mw, "%*.*le", 1, 2) $+ ", max abs " $+ ftos(jAbs, "%*.*le", 1, 2) $+ ")");

    /* (a) V_SW assembled from the analytic Jacobian by the proc's own
       assembly code (_quaidsSymCovPieces, _quaidsSymCovMeat) */
    eA = _quaidsDirectResid(w, mOut.bRaw~zeros(ng, 1), mOut.intcptFull, prices, totexp, mOut.u, aCtl);
    eA = eA[., 1:n1];
    zA = mOut.intcptFull~(prices[., 1:n1] - prices[., n])~prices[., n]~instr;
    { gA, aA, cA } = _quaidsSymCovPieces(-jAna, eA, inv(cH.sigma), mOut.bRaw[ng, .]', zA);
    psiA = (gA + (zA.*mOut.u)*(inv(cH.qzz)*cA'))*inv(aA);
    { meat, nCl } = _quaidsSymCovMeat(psiA, 0);
    vA = cH.cHC*meat/(nobs^2);
    { meat, nCl } = _quaidsSymCovMeat(psiA, clu);
    vACR = cC.cCR*meat/(nobs^2);

    /* (a) brute-force stacked-GMM sandwich, J held at the ANALYTIC
       Jacobian (no FD Jacobian in the reference) and Sigma fixed */
    vB = stackV(cC, mOut, w, prices, totexp, instr, aCtl, 0, cC.cHC, 0, -jAna);
    vBCR = stackV(cC, mOut, w, prices, totexp, instr, aCtl, clu, cC.cCR, 0, -jAna);
    mw = mixWorst(vA, vB, 1e-6, 1e-12);
    mwCR = mixWorst(vACR, vBCR, 1e-6, 1e-12);
    check(mw <= 1 and mwCR <= 1, lab $+ "(a) assembly fed the analytic Jacobian = brute-force sandwich, HC and CR (rtol 1e-6, atol 1e-12; worst/bound " $+ ftos(maxc(mw|mwCR), "%*.*le", 1, 2) $+ ")");
    fr = maxc(frobRel(cC.vSW, vB)|frobRel(cC.vSWCR, vBCR));
    check(fr <= 1e-6, lab $+ "(a) proc V_SW (frozen FD Jacobian) = brute-force sandwich, HC and CR (Frobenius rel " $+ ftos(fr, "%*.*le", 1, 2) $+ " <= 1e-6)");
    print "INFO  " $+ lab $+ "proc V_SW vs brute force, SEs entrywise rtol 1e-6 (v2.3 INFO): worst/bound HC " $+ ftos(mixWorst(sqrt(diag(cC.vSW)), sqrt(diag(vB)), 1e-6, 0), "%*.*le", 1, 2) $+ ", CR " $+ ftos(mixWorst(sqrt(diag(cC.vSWCR)), sqrt(diag(vBCR)), 1e-6, 0), "%*.*le", 1, 2);
    print "INFO  " $+ lab $+ "proc V_SW vs brute force, entrywise rtol 1e-6, atol 1e-12 (v2.1 literal, not gated): worst/bound HC " $+ ftos(mixWorst(cC.vSW, vB, 1e-6, 1e-12), "%*.*le", 1, 2) $+ ", CR " $+ ftos(mixWorst(cC.vSWCR, vBCR, 1e-6, 1e-12), "%*.*le", 1, 2);
    vB = stackV(cC, mOut, w, prices, totexp, instr, aCtl, 0, cC.cHC, 1, cH.jac);
    print "INFO  " $+ lab $+ "exact-Hessian sandwich (J differenced too) vs V_SW (HC), descriptive: Frobenius rel " $+ ftos(frobRel(vB, cC.vSW), "%*.*le", 1, 2) $+ ", max SE ratio-1 " $+ ftos(maxc(abs(sqrt(diag(vB)./diag(cC.vSW)) - 1)), "%*.*le", 1, 2);
    check(relDiff(cC.vSW, cC.vNV) > 1e-6, lab $+ "the two-step correction is not zero when rho /= 0");

    mZ = mOut;
    mZ.bRaw[ng, .] = zeros(1, n1);
    mZ.bFull = _quaidsDirectFull(mZ.bRaw, nIntFull);
    eZ = _quaidsDirectResid(w, mZ.bRaw~zeros(ng, 1), mOut.intcptFull, prices, totexp, mOut.u, aCtl);
    eZ = eZ[., 1:n1];
    mZ.crit = -ln(det(eZ'eZ/nobs));
    c0 = _quaidsSymMvpCov(mZ, w, intcpt, prices, totexp, instr, aCtl, clu);
    check(maxc(maxc(abs(c0.cross))) == 0, lab $+ "rho = 0: C is exactly zero");
    check(sameMat(c0.vSW, c0.vNV) and sameMat(c0.vSWCR, c0.vNVCR), lab $+ "rho = 0 (no first stage): V_SW equals NV exactly (HC and CR)");

    c1 = _quaidsSymMvpCov(mOut, w, intcpt, prices, totexp, instr, aCtl, seqa(1, 1, nobs));
    check(mixOk(c1.vSWCR, cH.vSW*(c1.cCR/cH.cHC), 1e-12, 0) and mixOk(c1.vNVCR, cH.vNV*(c1.cCR/cH.cHC), 1e-12, 0), lab $+ "(c) one observation per cluster: CR = HC times c_CR/c_HC (SW, NV; rtol 1e-12)");
    check(mixOk(c1.vH1CR, cH.vH1, 1e-12, 0), lab $+ "one observation per cluster: H1 CR1 = HC1 (G = T makes the CR1 factor T/(T-k); rtol 1e-12)");

    check(maxc(maxc(abs(cH.vIG*cH.bread*nobs - eye(cH.kS)))) <= 1e-8, lab $+ "IG = A^-1/T");

    vF = cC.vFullSW;
    sc = maxc(diag(vF));
    aAdd = ones(1, n).*.eye(ng+1);
    aHom = eye(n).*.(zeros(1, nIntFull)~ones(1, n)~zeros(1, 2));
    check(maxc(abs(diag(aAdd*vF*aAdd'))) <= 1e-12*sc, lab $+ "adding-up exact in V_full (zero variance of every row sum)");
    check(maxc(abs(diag(aHom*vF*aHom'))) <= 1e-12*sc, lab $+ "homogeneity exact in V_full (zero variance of every gamma column sum)");
    seG = reshape(cC.seFull[., 1], n, ng+1)';
    seG = seG[nIntFull+1:nIntFull+n, .];
    check(relDiff(seG, seG') <= 1e-12, lab $+ "symmetry: SE(gamma_ij) = SE(gamma_ji)");
    check(sameMat(cC.seFull[., 1], sqrt(diag(vF))), lab $+ "seFull[.,1] = sqrt(diag(V_full))");

    gNum = zeros(rows(cC.elasVec), cC.kS);
    j = 1;
    do while j <= cC.kS;
        hj = 1e-6*maxc(1|abs(cC.theta[j]));
        up = cC.theta;
        dn = cC.theta;
        up[j] = up[j] + hj;
        dn[j] = dn[j] - hj;
        gNum[., j] = (tauOf(up, idx, ng, n1, nIntFull) - tauOf(dn, idx, ng, n1, nIntFull))/(2*hj);
        j = j+1;
    endo;
    gErr = mixWorst(cC.elasGrad, gNum, 1e-6, 1e-10);
    check(gErr <= 1, lab $+ "elasticity gradient vs central differences (rtol 1e-6, atol 1e-10; worst/bound " $+ ftos(gErr, "%*.*le", 1, 2) $+ ")");
    check(relElem(cC.elasVec, tauOf(cC.theta, idx, ng, n1, nIntFull), 1) <= 1e-12, lab $+ "elasticities from theta via _quaidsDirectFull");

    wv = cC.elasW;
    check(abs(wv'cC.elasEta - 1) <= 1e-10, lab $+ "Engel aggregation sum_i w_i eta_i = 1");
    check(maxc(abs(cC.elasUnc'wv + wv)) <= 1e-10, lab $+ "Cournot aggregation sum_i w_i eps_ij = -w_j");
    check(maxc(abs(sumc(cC.elasUnc') + cC.elasEta)) <= 1e-10, lab $+ "homogeneity sum_j eps_ij + eta_i = 0");
    check(maxc(maxc(abs(wv.*cC.elasComp - (wv.*cC.elasComp)'))) <= 1e-10, lab $+ "Slutsky symmetry w_i epsc_ij = w_j epsc_ji");
    check(abs(sumc(wv) - 1) <= 1e-12, lab $+ "model shares at P0 add up to 1");

    /* ---- 4. H1 vs shipped quaidsRobustFit (Blanciforti only) ---- */
    if ds == 1;
        qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
        check(qOut.converged == 1, lab $+ "shipped iterated-AIDS fit converged");
        rOut = quaidsRobustFit(qOut, w, prices, totexp, aCtl);
        { vh, xh, uh } = _quaidsSymCovH1(rOut.b, w, qOut.intcptFull, prices, totexp, qOut.u, aCtl, 0);
        mw = mixWorst(vh, rOut.v, 1e-10, 0);
        check(mw <= 1, lab $+ "(d) H1 HC1 = quaidsRobustFit() on a shipped fit (rtol 1e-10; worst/bound " $+ ftos(mw, "%*.*le", 1, 2) $+ ")");
        rOut = quaidsRobustFit(qOut, w, prices, totexp, aCtl, clu);
        { vh, xh, uh } = _quaidsSymCovH1(rOut.b, w, qOut.intcptFull, prices, totexp, qOut.u, aCtl, clu);
        mw = mixWorst(vh, rOut.v, 1e-10, 0);
        check(mw <= 1, lab $+ "(d) H1 CR1 = quaidsRobustFit(clusterId) on a shipped fit (rtol 1e-10; worst/bound " $+ ftos(mw, "%*.*le", 1, 2) $+ ")");
    endif;

    ds = ds+1;
endo;

/* ---- 5. availability-flag failure paths (protocol 3.7) ---- */
check(scalmiss(_quaidsSymCovInv({ 1 2, 2 1 })), "flags: _quaidsSymCovInv returns missing on a non-PD matrix");
vm = { 2 0, 0 1 };
vm[2, 2] = miss(0, 0);
check(scalmiss(_quaidsSymCovInv(vm)), "flags: _quaidsSymCovInv returns missing on a matrix with a missing value");
check(not scalmiss(_quaidsSymCovInv({ 2 1, 1 2 })), "flags: _quaidsSymCovInv inverts a PD matrix");
check(_quaidsSymCovValid({ 1 0, 0 -1e-12 }) == 0, "flags: _quaidsSymCovValid is 0 on a negative diagonal");
vm = { 1 0, 0 1 };
vm[1, 2] = miss(0, 0);
check(_quaidsSymCovValid(vm) == 0, "flags: _quaidsSymCovValid is 0 with a missing value");
vm = { 1 0, 0 1 };
vm[2, 1] = __INFP;
check(_quaidsSymCovValid(vm) == 0, "flags: _quaidsSymCovValid is 0 with an Inf");
check(_quaidsSymCovValid({ 1 .5, .5 1 }) == 1, "flags: _quaidsSymCovValid is 1 on a valid matrix");

if nfail == 0;
    print "ALL " $+ ftos(ncheck, "%*.*lf", 1, 0) $+ " CHECKS PASSED";
else;
    print "" $+ ftos(nfail, "%*.*lf", 1, 0) $+ " CHECKS FAILED";
endif;
