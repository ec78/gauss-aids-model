/*
** dgp_catalogue_calibrate.e
**
** Roadmap stage E1: regenerates every calibration number quoted in
** dev/DGP_CATALOGUE.md from tests/quaidsdgp.src. Output is markdown-ready
** text; the catalogue tables were pasted from it. Dev-only (not a test,
** not run by run_source_tests.ps1). Runs in about two minutes on GAUSS
** 26.1.4; run it alone on the machine (it is the heaviest E1 job).
**
** Run from the dev/ directory:
**   tgauss -b -x dgp_catalogue_calibrate.e
**
** Sections:
**   A  per design: concentration parameter, guaranteed share bounds
**      (_quaidsDGPShareBounds), empirical min/max share and invalid count
**      over seeds 1..nsShare, median first-stage F over seeds 1..nsF,
**      reference-point Slutsky max eigenvalue;
**   B  curvature at the SAMPLE-MEAN point (the point quaidsCurvatureFit()
**      uses), with an evaluation written here independently of the
**      generator's K0: range and share of seeds with a positive largest
**      eigenvalue, at the design T and at T = 100;
**   C  endogeneity strength as correlations: Corr(rho_i*v, rho_i*v +
**      eps_i) per good (analytic, unconditional variances), and
**      Corr(d, totexp) where dlt /= 0;
**   D  true parameters (trueParams) for each design;
**   E  true elasticities at the reference point (income; compensated
**      own-price), via src/quaidselas.src's _quaidsElas();
**   G  D21/D22 properties required by the A1 covariance protocol
**      (section 6.4): D21's h range and E[h^2]; D22's intra-cluster
**      correlations (one-way ANOVA, averaged over seeds 1..nsF);
**   F  pseudo-true values for the misspecified fits (D18 fitted by
**      iterated AIDS; D19 fitted without d, in IV and in exogenous
**      mode), each at T = ptT on two seeds:
**      the average, and the largest seed-to-seed difference as a Monte
**      Carlo error indicator.
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../tests/quaidsdgp.src;

nsShare = 2000;
nsF = 200;
nsCurv = 2000;
ptT = 200000;

/* Largest eigenvalue of the leading (N-1) block of quaidsSlutzky()'s
   matrix for truth tp at point (pPt N x 1 log prices, xPt log
   expenditure, dPt demographic), written from src/quaidscurvature.src's
   evaluation, not from tests/quaidsdgp.src. */
proc (1) = slutMaxAt(tp, q, n, pPt, xPt, dPt);
    local alpha, ga, be, la, a_p, lx, b_p, w, m, k;
    alpha = tp[1, .] + dPt*tp[2, .];
    ga = tp[3:2+n, .];
    be = tp[3+n, .];
    if q;
        la = tp[4+n, .];
    else;
        la = zeros(1, n);
    endif;
    a_p = alpha*pPt + .5*pPt'ga*pPt;
    lx = xPt - a_p;
    b_p = exp(be*pPt);
    w = alpha' + ga'pPt + be'lx + la'(lx^2)/b_p;
    m = la*lx/b_p;
    k = ga - diagrv(eye(n), w) + w*w' + (be'be + be'm + m'be + 2*m'm)*lx;
    k = k[1:n-1, 1:n-1];
    retp(maxc(eigh((k + k')/2)));
endp;

proc (1) = firstStageF(d, p, x, z);
    local n, zz, zf, r0, r1;
    n = cols(p);
    zz = ones(rows(x), 1)~d~(p[., 1:n-1] - p[., n]);
    zf = zz~z;
    r0 = x - zz*(x/zz);
    r1 = x - zf*(x/zf);
    retp(((r0'r0 - r1'r1)/cols(z))/(r1'r1/(rows(x) - cols(zf))));
endp;

proc (0) = printRow(lbl, x, dec);
    local i, s;
    s = "| " $+ lbl $+ " |";
    i = 1;
    do while i <= cols(x);
        s = s $+ " " $+ ftos(x[i], "%*.*lf", 1, dec) $+ " |";
        i = i + 1;
    endo;
    print s;
endp;

ndes = _quaidsDGPCount();

print "== A: validity, IV strength, reference curvature ==";
print "| ID | mu2 | bound lo / hi | min / max share | invalid | median F | ref max eig |";
id = 1;
do while id <= ndes;
    spec = _quaidsDGPSpec(id);
    bnd = _quaidsDGPShareBounds(spec);
    mn = 1;
    mx = 0;
    nbad = 0;
    fs = zeros(nsF, 1);
    s = 1;
    do while s <= nsShare;
        { w, d, p, x, z, tp } = _quaidsDGPGenerateRaw(spec, s);
        { ok, a1, a2, ae } = _quaidsDGPValidate(w, d, p, x, z);
        nbad = nbad + (ok == 0);
        mn = minc(mn|a1);
        mx = maxc(mx|a2);
        if s <= nsF;
            fs[s] = firstStageF(d, p, x, z);
        endif;
        s = s + 1;
    endo;
    { kmax, k } = _quaidsDGPRefSlutzky(spec, tp);
    mu2 = spec[2]*spec[25]*spec[6]^2/spec[7]^2;
    print "| " $+ _quaidsDGPName(id) $+ " | " $+ ftos(mu2, "%*.*lf", 1, 1)
        $+ " | " $+ ftos(minc(bnd[1, .]'), "%*.*lf", 1, 4) $+ " / " $+ ftos(maxc(bnd[2, .]'), "%*.*lf", 1, 4)
        $+ " | " $+ ftos(mn, "%*.*lf", 1, 4) $+ " / " $+ ftos(mx, "%*.*lf", 1, 4)
        $+ " | " $+ ftos(nbad, "%*.*lf", 1, 0)
        $+ " | " $+ ftos(median(fs), "%*.*lf", 1, 1)
        $+ " | " $+ ftos(kmax, "%*.*lf", 1, 5) $+ " |";
    id = id + 1;
endo;

print;
print "== B: curvature at the sample-mean point ==";
print "| ID | T | min / median / max of largest eigenvalue | share positive |";
cds = 15|16|20|24;
tt = 0|100;
i = 1;
do while i <= rows(cds);
    j = 1;
    do while j <= rows(tt);
        spec = _quaidsDGPSpec(cds[i]);
        if tt[j] > 0;
            spec[2] = tt[j];
        endif;
        n = spec[1];
        ev = zeros(nsCurv, 1);
        s = 1;
        do while s <= nsCurv;
            { w, d, p, x, z, tp } = _quaidsDGPGenerate(spec, s);
            ev[s] = slutMaxAt(tp, spec[3], n, meanc(p), meanc(x), meanc(d));
            s = s + 1;
        endo;
        print "| " $+ _quaidsDGPName(cds[i]) $+ " | " $+ ftos(spec[2], "%*.*lf", 1, 0)
            $+ " | " $+ ftos(minc(ev), "%*.*le", 1, 2) $+ " / " $+ ftos(median(ev), "%*.*le", 1, 2)
            $+ " / " $+ ftos(maxc(ev), "%*.*le", 1, 2)
            $+ " | " $+ ftos(100*meanc(ev .> 0), "%*.*lf", 1, 1) $+ "% |";
        j = j + 1;
    endo;
    i = i + 1;
endo;

print;
print "== C: endogeneity correlations Corr(rho_i v, rho_i v + eps_i), per good ==";
id = 1;
do while id <= ndes;
    spec = _quaidsDGPSpec(id);
    n = spec[1];
    { w, d, p, x, z, tp } = _quaidsDGPGenerate(spec, 1);
    ro = tp[rows(tp), .];
    rv = abs(ro)*spec[7];
    cr = rv./sqrt(rv^2 + spec[9]^2*(1 - 1/n));
    call printRow(_quaidsDGPName(id), cr, 2);
    if spec[14] /= 0;
        print "    Corr(d, totexp) = " $+ ftos(spec[14]/sqrt(spec[25]*spec[6]^2 + spec[14]^2 + spec[7]^2), "%*.*lf", 1, 3);
    endif;
    id = id + 1;
endo;

print;
print "== D: true parameters ==";
id = 1;
do while id <= ndes;
    spec = _quaidsDGPSpec(id);
    { w, d, p, x, z, tp } = _quaidsDGPGenerate(spec, 1);
    print "#### " $+ _quaidsDGPName(id);
    i = 1;
    do while i <= rows(tp);
        call printRow(ftos(i, "%*.*lf", 1, 0), tp[i, .], 4);
        i = i + 1;
    endo;
    id = id + 1;
endo;

print;
print "== E: reference-point elasticities (income | compensated own-price) ==";
id = 1;
do while id <= ndes;
    spec = _quaidsDGPSpec(id);
    n = spec[1];
    { w, d, p, x, z, tp } = _quaidsDGPGenerate(spec, 1);
    ctl = quaidsControlCreate;
    ctl.linear = (spec[3] == 0);
    { er, ep, epc } = _quaidsElas(tp, 1|0, zeros(n, 1), spec[20], ctl);
    call printRow(_quaidsDGPName(id) $+ " income", er', 3);
    call printRow(_quaidsDGPName(id) $+ " comp. own-price", diag(epc)', 3);
    id = id + 1;
endo;

print;
print;
print "== G: D21 heteroskedasticity and D22 clustering ==";
s21 = _quaidsDGPSpec(21);
print "D21: h in [" $+ ftos(s21[21], "%*.*lf", 1, 3) $+ ", " $+ ftos(s21[21] + s21[22], "%*.*lf", 1, 3)
    $+ "], max/min " $+ ftos((s21[21] + s21[22])/s21[21], "%*.*lf", 1, 2)
    $+ ", E[h^2] " $+ ftos(s21[21]^2 + s21[21]*s21[22] + s21[22]^2/3, "%*.*lf", 1, 4);
proc (1) = iccOf(y, g, m);
    local gm, msb, msw, cid;
    gm = meanc(reshape(y, g, m)');
    msb = m*sumc((gm - meanc(gm))^2)/(g - 1);
    cid = ceil(seqa(1, 1, g*m)/m);
    msw = sumc((y - gm[cid]).^2)/(g*m - g);
    retp((msb - msw)/(msb + (m - 1)*msw));
endp;
s22 = _quaidsDGPSpec(22);
n = s22[1];
iccs = zeros(nsF, 13);
s = 1;
do while s <= nsF;
    { w, d, p, x, z, tp } = _quaidsDGPGenerate(s22, s);
    v = x - s22[20] - s22[6]*z - s22[14]*d;
    a_p = p*tp[1, .]' + d.*(p*tp[2, .]') + .5*sumc(((p*tp[3:2+n, .]).*p)');
    ee = w - tp[1, .] - d*tp[2, .] - p*tp[3:2+n, .] - (x - a_p)*tp[3+n, .] - v*tp[rows(tp), .];
    iccs[s, 1] = iccOf(v, 100, 30);
    j = 1;
    do while j <= n;
        iccs[s, 1+j] = iccOf(ee[., j], 100, 30);
        iccs[s, 6+j] = iccOf(p[., j], 100, 30);
        j = j + 1;
    endo;
    iccs[s, 12] = iccOf(z, 100, 30);
    iccs[s, 13] = iccOf(d, 100, 30);
    s = s + 1;
endo;
call printRow("D22 mean ICC: v | eps_1..5 | ln p_1..5 | z | d", meanc(iccs)', 3);

print "== F: pseudo-true values (iterated AIDS, homogeneity+symmetry) ==";
/* (design, exogenous mode): D18 fitted by AIDS (IV); D19 fitted without d,
   in IV mode and in exogenous mode */
pt = (18~0)|(19~0)|(19~1);
i = 1;
do while i <= rows(pt);
    spec = _quaidsDGPSpec(pt[i, 1]);
    spec[2] = ptT;
    ctl = quaidsControlCreate;
    ctl.homogenous = 1;
    ctl.linear = 1;
    ctl.maxiter = 200;
    ctl.err = 1e-8;
    if pt[i, 2];
        ctl = quaidsSetExpenditureMode(ctl, "exogenous");
    endif;
    s = 1;
    do while s <= 2;
        { w, d, p, x, z, tp } = _quaidsDGPGenerate(spec, s);
        if pt[i, 1] == 19;
            qo = quaidsFit(w, 0, p, x, z, ctl);
        else;
            qo = quaidsFit(w, d, p, x, z, ctl);
        endif;
        print _quaidsDGPName(pt[i, 1]) $+ " exogenous " $+ ftos(pt[i, 2], "%*.*lf", 1, 0)
            $+ " seed " $+ ftos(s, "%*.*lf", 1, 0)
            $+ ": converged " $+ ftos(qo.converged, "%*.*lf", 1, 0)
            $+ ", iterations " $+ ftos(qo.iterations, "%*.*lf", 1, 0);
        if s == 1;
            b1 = qo.bS;
        else;
            b2 = qo.bS;
        endif;
        s = s + 1;
    endo;
    print "#### pseudo-true " $+ _quaidsDGPName(pt[i, 1]) $+ " exogenous "
        $+ ftos(pt[i, 2], "%*.*lf", 1, 0) $+ " (max seed difference "
        $+ ftos(maxc(maxc(abs(b1 - b2))), "%*.*le", 1, 1) $+ ")";
    bb = (b1 + b2)/2;
    j = 1;
    do while j <= rows(bb);
        call printRow(ftos(j, "%*.*lf", 1, 0), bb[j, .], 4);
        j = j + 1;
    endo;
    i = i + 1;
endo;
