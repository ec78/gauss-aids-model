/*
** dc2_prereq.e -- D-C2.4 run prerequisite 4, GAUSS part (protocol
** sections 3.3, 11.2 and 11.3), plus harness self-checks of the cell
** layout. Catalogue seeds 1-5 and the published Blanciforti86 data only;
** no study seed is generated.
**
**   A  Cell layout: 219 cells; cell formulas of section 5; R_c; the seed
**      range of block P; specs coincide with the named catalogue designs
**      of section 4.1 (D13, D01, D10-D12, D06 with rhoScale 0, D07), and
**      the rhoMult = 0.2 rho row is within 4e-5 of D14's (section 4.1).
**   B  V3 check 1 (positive control, section 3.3): with O, the harness
**      replay reproduces qOut.homogV and qOut.bestV to 1e-10 (max abs) for
**      LA-AIDS, iterated AIDS and QUAIDS on D13 / D02-rho0, T = 250
**      (cells 101, 113, 125), seeds 1-5.
**   C  V3 check 2 (section 11.2): homogenous = 0, LA-AIDS, Blanciforti86
**      (the configuration of block C2 of quaids_exogenous_published_test.e):
**      V3 = the independent numpy plain-covariance Wald 98.3790538654
**      (python_exogenous_reference_output.txt) to 1e-8 relative.
**
** Run from this directory: tgauss -b -x dc2_prereq.e
*/
new;
#include dc2_includes.inc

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

/* ---------------------------------------------------------------- A -- */
cells = seqa(101, 1, 36) | seqa(141, 1, 3) | seqa(201, 1, 180);
okAll = 1;
formOk = 1;
nR = 0;
i = 1;
do while i <= rows(cells);
    c = cells[i];
    { ok, blk, m, ti, il, k } = _dc2CellInfo(c);
    okAll = okAll and ok;
    if blk == 1;
        formOk = formOk and c == 100 + 12*(m-1) + 4*(ti-1) + il and _dc2CellR(c) == 2000;
    elseif blk == 2;
        formOk = formOk and c == 140 + m and il == 1 and _dc2CellR(c) == 2000;
    else;
        formOk = formOk and c == 200 + 60*(m-1) + 20*(ti-1) + 5*(il-1) + k and _dc2CellR(c) == 1000;
    endif;
    nR = nR + _dc2CellR(c);
    i = i + 1;
endo;
call check(okAll and formOk, "A1 cells 101-136, 141-143, 201-380 decode and re-encode by the section 5 formulas; R_c = 2000/2000/1000");
call check(nR == 258000, "A2 total replications 258,000 (section 6)");
bad = 0;
c = 100;
do while c <= 400;
    { ok, blk, m, ti, il, k } = _dc2CellInfo(c);
    if ok and sumc(cells .== c) /= 1;
        bad = 1;
    endif;
    if not ok and sumc(cells .== c) == 1;
        bad = 1;
    endif;
    c = c + 1;
endo;
call check(not bad, "A3 no other cell number in 100-400 decodes as valid");
call check(_dc2Seed(1, 101, 1) == 31010001 and _dc2Seed(1, 380, 1000) == 33801000
    and _dc2Seed(1, 143, 2000) == 31432000, "A4 block P seeds: 31,010,001 (101, r 1) .. 33,801,000 (380, r 1000)");
call check(_dc2SeedOK(1, 101, 1, 31010001) and not _dc2SeedOK(1, 101, 1, 1) and not _dc2SeedOK(1, 101, 2001, 31012001)
    and not _dc2SeedOK(1, 201, 1001, 32011001) and not _dc2SeedOK(0, 101, 1, 31010001) and _dc2SeedOK(0, 101, 5, 5)
    and not _dc2SeedOK(0, 101, 6, 6) and not _dc2SeedOK(1, 102, 1, 31010001)
    and _dc2SeedOK(2, 380, 1000, 33801000) and not _dc2SeedOK(2, 102, 1, 31020001) and not _dc2SeedOK(2, 101, 2, 31010002),
    "A5 seed rules: study only block P of the requested cell, smoke only seeds 1-5, det only its subset");
call check(_dc2SeedOK(2, 101, 2000, 31012000) and _dc2SeedOK(2, 201, 1000, 32011000) and _dc2SeedOK(2, 201, 500, 32010500)
    and not _dc2SeedOK(2, 101, 1000, 31011000) and not _dc2SeedOK(2, 136, 500, 31360500) and not _dc2SeedOK(2, 201, 2000, 32012000),
    "A5b det seeds only r in {1, R_c} (+ 500 for a power cell, s9.3 reduction) -- review item 10");
xf = { 1 2, 3 4 };
xm = xf; xm[1, 2] = miss(0, 0);
xi = xf; xi[2, 1] = __INFP;
xn = xf; xn[2, 2] = -__INFP;
call check(_dc2AllFinite(xf) and not _dc2AllFinite(xm) and not _dc2AllFinite(xi) and not _dc2AllFinite(xn)
    and not _dc2AllFinite(miss(0, 0)) and _dc2AllFinite(0),
    "A5c _dc2AllFinite rejects missing and +-Inf inside a non-scalar matrix (scalinfnanmiss does not) -- review item 8");
struct quaidsOut qT;
qT.converged = 1;
qT.bestB = xf;
t1 = _dc2Trapped(qT);
qT.bestB = xm;
t2 = _dc2Trapped(qT);
qT.bestB = xf;
qT.converged = miss(0, 0);
t3 = _dc2Trapped(qT);
call check(t1 == 0 and t2 == 1 and t3 == 1, "A5d TRAPPED: a non-finite bestB matrix or a missing converged is trapped; a finite fit is not -- review item 8");
{ g1, w1 } = _dc2LaCheck(1, 1, 1, 10, 10*(1+1e-9));
{ g2, w2 } = _dc2LaCheck(1, 1, 1, 10, 10*(1+1e-7));
{ g3, w3 } = _dc2LaCheck(1, 1, 0, 10, miss(0, 0));
{ g4, w4 } = _dc2LaCheck(1, 0, 1, miss(0, 0), 10);
{ g5, w5 } = _dc2LaCheck(2, 1, 0, 10, miss(0, 0));
{ g6, w6 } = _dc2LaCheck(1, 0, 0, miss(0, 0), miss(0, 0));
call check(not w1 and w2 and w3 and g3 == 1 and w4 and not w5 and scalmiss(g5) and not w6,
    "A5e LA-AIDS G-ID: V1 = V2 to 1e-8 relative, and different availability is a violation (iterated models exempt) -- review item 12");
v = _dc2GaussVersion();
call check(strlen(v) >= 5 and strindx(v, ".", 1) > 0, "A5f GAUSS version read from the running process: " $+ v $+ " -- review item 9");

s = _dc2Spec(109);
call check(s == _quaidsDGPSpec(13), "A6 cell 109 (LA-AIDS, T 3000, S, size) is D13-EXOG-NULL");
call check(_dc2Spec(245) == _quaidsDGPSpec(1), "A7 cell 245 (T 3000, S, rhoMult 1) is D01-BASE-AIDS");
call check(_dc2Spec(250) == _quaidsDGPSpec(10) and _dc2Spec(255) == _quaidsDGPSpec(11) and _dc2Spec(260) == _quaidsDGPSpec(12),
    "A8 cells 250, 255, 260 (T 3000, M/W/V, rhoMult 1) are D10, D11, D12");
s = _quaidsDGPSpec(6);
s[8] = 0;
call check(_dc2Spec(141) == s and _dc2Spec(142) == s, "A9 cells 141, 142 are D06-SMALL-T100-AIDS with rhoScale 0");
s = _quaidsDGPSpec(2);
s[2] = 100;
s[8] = 0;
call check(_dc2Spec(143) == s, "A10 cell 143 is D02 at T 100 with rhoScale 0");
call check(_dc2Spec(325) == _quaidsDGPSpec(7), "A11 cell 325 (QUAIDS, T 250, S, rhoMult 1) is D07-SMALL-T250-QUAIDS");
s = _quaidsDGPSpec(2);
s[8] = 0;
call check(_dc2Spec(133) == s, "A12 cell 133 (QUAIDS, T 3000, S, size) is D02/rho0");
{ al, al1, ga, be, la, ro, ws } = _quaidsDGPTruth(_dc2Spec(244));
{ al, al1, ga, be, la, ro14, ws } = _quaidsDGPTruth(_quaidsDGPSpec(14));
call check(maxc(abs(ro' - ro14')) <= 4e-5 and maxc(abs(ro' - ro14')) > 0,
    "A13 cell 244 (rhoMult 0.2) rho row within 4e-5 of D14's re-rounded row (max diff " $+ ftos(maxc(abs(ro' - ro14')), "%*.*le", 1, 2) $+ ")");
{ al, al1, ga, be, la, ro0, ws } = _quaidsDGPTruth(_dc2Spec(101));
call check(maxc(abs(ro0')) == 0, "A14 size cells: true rho row is exactly zero");
mu = _dc2Mu2(_dc2Spec(101)) | _dc2Mu2(_dc2Spec(110)) | _dc2Mu2(_dc2Spec(111)) | _dc2Mu2(_dc2Spec(112)) | _dc2Mu2(_dc2Spec(141));
call check(abs(mu[1] - 2250) < 1e-9 and abs(mu[2] - 100) < 1e-9 and abs(mu[3] - 10) < 1e-9 and abs(mu[4] - 2) < 1e-9 and abs(mu[5] - 900) < 1e-9,
    "A15 mu2: S 9T (2250 at T 250), M 100, W 10, V 2, small T 900");
rmv = zeros(5, 1);
k = 1;
do while k <= 5;
    s = _dc2Spec(200 + k);
    rmv[k] = s[26];
    k = k + 1;
endo;
s = _dc2Spec(201);
call check(rmv == (.025|.05|.1|.2|1) and s[8] == .1, "A16 power grid rhoMult 0.025/0.05/0.1/0.2/1 at rhoScale 0.1");

/* ---------------------------------------------------------------- B -- */
pc = 101|113|125;
j = 1;
do while j <= 3;
    c = pc[j];
    { ok, blk, m, ti, il, k } = _dc2CellInfo(c);
    spec = _dc2Spec(c);
    aCtl = _dc2Ctl(m);
    mxh = 0;
    mxb = 0;
    mxbb = 0;
    allSym = 1;
    allOk0 = 1;
    seed = 1;
    do while seed <= 5;
        { w, d, lnp, totexp, z, tp } = _quaidsDGPGenerate(spec, seed);
        qI = quaidsFit(w, d, lnp, totexp, z, aCtl);
        { b, vh1, vh0 } = _dc2Replay(w, d, lnp, totexp, z, aCtl);
        { ok0, vb1, vh1x, vb0 } = _dc2V3Cov(qI, w, d, lnp, totexp, z, aCtl);
        mxh = maxc(mxh | _dc2MaxAbs(vh1, qI.homogV));
        mxb = maxc(mxb | _dc2MaxAbs(vb1, qI.bestV));
        mxbb = maxc(mxbb | _dc2MaxAbs(b, qI.homogB));
        allSym = allSym and qI.symValid == 1 and qI.converged == 1;
        allOk0 = allOk0 and ok0 == 1;
        { va3, s3, p3, df3, rs3, uc3, us3 } = _quaidsUWald(qI.bestB, vb0, qI.n);
        { s1, p1, df1 } = quaidsExogeneityTest(qI);
        print "    cell " $+ ftos(c, "%*.*lf", 1, 0) $+ " seed " $+ ftos(seed, "%*.*lf", 1, 0)
            $+ ": homogV diff " $+ ftos(_dc2MaxAbs(vh1, qI.homogV), "%*.*le", 1, 3)
            $+ ", bestV diff " $+ ftos(_dc2MaxAbs(vb1, qI.bestV), "%*.*le", 1, 3)
            $+ ", iter " $+ ftos(qI.iterations, "%*.*lf", 1, 0) $+ ", V3 valid " $+ ftos(va3, "%*.*lf", 1, 0);
        seed = seed + 1;
    endo;
    call check(allSym, "B" $+ ftos(j, "%*.*lf", 1, 0) $+ "a cell " $+ ftos(c, "%*.*lf", 1, 0) $+ " (" $+ qI.model $+ "): all 5 IV fits converged with symValid = 1");
    call check(mxbb <= 1e-10, "B" $+ ftos(j, "%*.*lf", 1, 0) $+ "b replayed homogB = qOut.homogB, max abs " $+ ftos(mxbb, "%*.*le", 1, 3));
    call check(mxh <= 1e-10, "B" $+ ftos(j, "%*.*lf", 1, 0) $+ "c replay with O reproduces qOut.homogV to 1e-10, max abs " $+ ftos(mxh, "%*.*le", 1, 3));
    call check(mxb <= 1e-10, "B" $+ ftos(j, "%*.*lf", 1, 0) $+ "d replay with O reproduces qOut.bestV to 1e-10, max abs " $+ ftos(mxb, "%*.*le", 1, 3));
    call check(allOk0, "B" $+ ftos(j, "%*.*lf", 1, 0) $+ "e O = 0 covariance: symmetry-step inversions succeed on all 5 seeds");
    j = j + 1;
endo;

/* ---------------------------------------------------------------- C -- */
data = loadd("../../../tests/fixtures/published/blanciforti86_food32.csv");
w = data[., "wFood1" "wFood2" "wFood3" "wFood4"];
prices = ln(data[., "pFood1" "pFood2" "pFood3" "pFood4"]);
totexp = ln(data[., "xFood"]);
instr = ln(data[., "xAgg"]);
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
aCtl.homogenous = 0;
qIV = quaidsFit(w, 0, prices, totexp, instr, aCtl);
{ ok0, vb1, vh1, vb0 } = _dc2V3Cov(qIV, w, 0, prices, totexp, instr, aCtl);
{ va3, s3, p3, df3, rs3, uc3, us3 } = _quaidsUWald(qIV.bestB, vb0, qIV.n);
{ s1, p1, df1 } = quaidsExogeneityTest(qIV);
print "    Blanciforti86: V1 = " $+ ftos(s1, "%*.*lf", 1, 10) $+ ", V3 = " $+ ftos(s3, "%*.*lf", 1, 10)
    $+ ", V3 rel. diff from 98.3790538654 = " $+ ftos(abs(s3/98.3790538654 - 1), "%*.*le", 1, 3);
call check(_dc2MaxAbs(vb1, qIV.bestV) <= 1e-10, "C1 homogenous = 0 replay with O reproduces bestV to 1e-10 (non-homogeneous recovery branch)");
call check(va3 == 1 and df3 == 3 and abs(s3/98.3790538654 - 1) < 1e-8,
    "C2 V3 (O = 0) equals the independent numpy plain-covariance Wald 98.3790538654 to 1e-8 relative");
call check(abs(s1/24.9032733587 - 1) < 1e-7, "C3 V1 on the same fit is the pinned 24.9032733587 (bestV) -- V1 and V3 differ only in the covariance");

print;
print "-----------------------------------------------------------";
if nfail == 0;
    print "DC2 PREREQ: " $+ ftos(ncheck, "ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print "DC2 PREREQ: " $+ ftos(nfail, "%*.*lf CHECKS FAILED", 1, 0) $+ ftos(ncheck, " (of %*.*lf total)", 1, 0);
endif;
print "-----------------------------------------------------------";
