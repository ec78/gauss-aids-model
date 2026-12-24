/*
** quaids_weakiv_test.e
**
** D-C2.3 weak-instrument statistics (dev/EXOGENOUS_EXPENDITURE_MODE_DESIGN.md
** sections 3.4 and 7.2): quaidsWeakIVFit() against R (lm + car +
** sandwich) and Python (statsmodels) on Blanciforti86 (L = 1) and the
** deterministic synthetic file weakiv_synth_L3.csv (L = 3, unweighted and
** weighted), classical / HC1 / CR1; exact internal identities; the
** Stock-Yogo lookup; a descriptive Monte Carlo of the mean partial F.
** Reference numbers: tests/fixtures/published/generate_r_exogenous_reference.R
** section D and python_exogenous_reference_check.py (both agree to 1e-10).
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_weakiv_test.e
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

proc (1) = relErr(a, b);
    retp(maxc(maxc(abs(a - b)./abs(b))));
endp;

tol = 1e-8;

/* ---------------- Blanciforti86, L = 1 ---------------- */
data = loadd("fixtures/published/blanciforti86_food32.csv");
w = data[., "wFood1" "wFood2" "wFood3" "wFood4"];
prices = ln(data[., "pFood1" "pFood2" "pFood3" "pFood4"]);
totexp = ln(data[., "xFood"]);
instr = ln(data[., "xAgg"]);
cl = ceil(seqa(1, 1, 32)/4);

o = quaidsWeakIVFit(0, prices, totexp, instr);
call check(relErr(o.partialF, 27.0918235786) < tol and relErr(o.robustF, 24.0580318601) < tol
    and o.robustType $== "HC1", "Blanciforti86 L=1: classical and HC1 partial F equal R car/sandwich and statsmodels");
call check(relErr(o.partialRsq, 0.510282407959) < tol and relErr(o.pi2, 0.14826924799) < tol,
    "Blanciforti86 L=1: partial R2 and first-stage instrument coefficient equal R/statsmodels");
oc = quaidsWeakIVFit(0, prices, totexp, instr, cl);
call check(relErr(oc.robustF, 11.6367751911) < tol and oc.robustType $== "CR1" and oc.nClusters == 8
    and oc.robustFDf2 == 7 and oc.partialF == o.partialF,
    "Blanciforti86 L=1, 8 clusters: CR1 partial F equals sandwich::vcovCL(HC1) and statsmodels cluster");

/* identity: with L = 1 the classical partial F is the instrument t^2 of
   the IV first stage, quaidsFit() scales its first-stage variance by 1/T, the partial F by 1/(T-k) */
aCtl = quaidsControlCreate();
aCtl.linear = 1; aCtl.maxiter = 1;
qIV = quaidsFit(w, 0, prices, totexp, instr, aCtl);
tz = qIV.ivT[rows(qIV.ivT)];
call check(abs(o.partialF - tz^2*qIV.ivDf/qIV.nobs) < 1e-9*o.partialF and o.partialFDf2 == qIV.ivDf,
    "identity: partial F = (first-stage instrument t)^2 * (T-k)/T for L = 1 (quaidsFit's first stage)");
call check(o.partialF < qIV.ivFstat, "overall first-stage F (ivFstat) exceeds the partial F here: prices carry most of the fit");

/* ---------------- synthetic, L = 3 ---------------- */
S = loadd("fixtures/published/weakiv_synth_L3.csv");
sp = S[., "lp1" "lp2" "lp3"];
sx = S[., "lx"];
sz = S[., "z1" "z2" "z3"];
ss = S[., "s1"];
scl = S[., "cl"];
swt = S[., "wt"];
o3 = quaidsWeakIVFit(ss, sp, sx, sz, scl);
call check(relErr(o3.partialF, 3.81696202404) < tol and relErr(o3.robustF, 7.45714537572) < tol
    and relErr(o3.partialRsq, 0.0927566130666) < tol,
    "synthetic L=3 (30 clusters): classical F, CR1 F and partial R2 equal R/statsmodels");
call check(relErr(o3.pi2, 0.131905248388|0.0265496389469|0.00726235522404) < 1e-7,
    "synthetic L=3: instrument coefficients equal R/statsmodels");
o3h = quaidsWeakIVFit(ss, sp, sx, sz);
call check(relErr(o3h.robustF, 3.32658283) < tol and o3h.primaryStat $== "classical",
    "synthetic L=3: HC1 F equals R/statsmodels; unweighted primary statistic is classical");
o3w = quaidsWeakIVFit(ss, sp, sx, sz, scl, swt);
call check(relErr(o3w.partialF, 4.63319813206) < tol and relErr(o3w.robustF, 7.79243989774) < tol
    and relErr(o3w.partialRsq, 0.11040221744) < tol and o3w.primaryStat $== "robust" and o3w.weighted == 1,
    "synthetic L=3 weighted: classical, CR1 and partial R2 equal R lm(weights)/statsmodels WLS; robust is primary");
o3wh = quaidsWeakIVFit(ss, sp, sx, sz, 0, swt);
call check(relErr(o3wh.robustF, 3.67207879398) < tol, "synthetic L=3 weighted: HC1 F equals R/statsmodels");
o3w2 = quaidsWeakIVFit(ss, sp, sx, sz, 0, 3*swt);
call check(abs(o3w2.partialF - o3wh.partialF) < 1e-10*o3wh.partialF and abs(o3w2.robustF - o3wh.robustF) < 1e-10*o3wh.robustF,
    "partial F (classical and robust) is invariant to rescaling the weights");

/* identity: classical partial F = ((SSR_r - SSR_u)/L)/(SSR_u/(T-k)) by hand */
Z1 = ones(rows(sx), 1)~ss~sp;
Z = Z1~sz;
eu = sx - Z*(invpd(Z'Z)*Z'sx);
er = sx - Z1*(invpd(Z1'Z1)*Z1'sx);
Fh = ((er'er - eu'eu)/3)/(eu'eu/(rows(sx) - cols(Z)));
call check(abs(o3h.partialF - Fh) < 1e-10*Fh, "identity: classical partial F equals the restricted/unrestricted SSR form");

/* ---------------- Stock-Yogo lookup ---------------- */
{ sz1, sb1 } = _quaidsStockYogo(1);
{ sz3, sb3 } = _quaidsStockYogo(3);
{ sz4, sb4 } = _quaidsStockYogo(4);
{ sz30, sb30 } = _quaidsStockYogo(30);
{ sz31, sb31 } = _quaidsStockYogo(31);
call check(sz1[1] == 16.38 and sz1[4] == 5.53 and scalmiss(sb1[1]), "Stock-Yogo L=1: 10% size 16.38, 25% size 5.53; relative bias undefined");
call check(sz3[1] == 22.30 and sb3[1] == 13.91 and sb3[4] == 5.39, "Stock-Yogo L=3: size 22.30, relative bias 13.91 .. 5.39");
call check(sz4 == (24.58|13.96|10.26|8.31) and sb4 == (16.85|10.27|6.71|5.34),
    "Stock-Yogo L=4: the row reprinted in Stata's ivregress postestimation manual");
call check(sz30 == (86.17|44.78|30.72|23.65) and sb30 == (21.42|11.32|6.09|4.29),
    "Stock-Yogo L=30: last tabulated row (size 86.17, bias 21.42 .. 4.29)");
call check(scalmiss(sz31[1]) and scalmiss(sb31[4]), "Stock-Yogo L=31: beyond the published table, values missing");
call check(o.weak10Size == 0 and o3h.weak10Size == 1, "weak10Size: Blanciforti F 27.1 > 16.38 (not weak); synthetic F 3.8 < 22.30 (weak)");
sz4i = sz~(sz[., 1].*sz[., 2]);
o4 = quaidsWeakIVFit(ss, sp, sx, sz4i);
call check(o4.ninst == 4 and o4.syCritSize[1] == 24.58 and o4.weak10Size == (o4.partialF < 24.58),
    "L = 4: weak10Size uses the tabulated 10% size value 24.58");
call printQuaidsWeakIV(o4);
call printQuaidsWeakIV(o3w);

/* ---------------- descriptive Monte Carlo ---------------- */
/* E[F] for the partial F under a known concentration parameter mu2 is
   about (T-k)/(T-k-2) * (1 + mu2/L); checked to within 10%, descriptive */
T = 400; L = 2; mu2 = 40; nrep = 300;
rndseed 20261223;
Fs = zeros(nrep, 1);
pr = 0.1*rndn(T, 3);
z = rndn(T, L);
rr = 1;
do while rr <= nrep;
    x = 1 + pr*(0.5|-0.3|0.2) + z*(sqrt(mu2/(T*L))*ones(L, 1)) + rndn(T, 1);
    omc = quaidsWeakIVFit(0, pr, x, z);
    Fs[rr] = omc.partialF;
    rr = rr + 1;
endo;
xw = pr~ones(T, 1);
zc = z - xw*(invpd(xw'xw)*xw'z);
mu2act = (sqrt(mu2/(T*L))*ones(1, L))*(zc'zc)*(sqrt(mu2/(T*L))*ones(L, 1));
eF = ((T-6)/(T-8))*(1 + mu2act/L);
print "Monte Carlo mean partial F " meanc(Fs) " expected " eF " (mu2 realised " mu2act ")";
call check(abs(meanc(Fs)/eF - 1) < 0.10, "Monte Carlo (R = 300): mean partial F within 10% of (T-k)/(T-k-2)*(1 + mu2/L)");

print;
print "-----------------------------------------------------------";
if nfail == 0;
    print ftos(ncheck, "WEAK-IV TEST: ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print ftos(nfail, "WEAK-IV TEST: %*.*lf CHECKS FAILED", 1, 0);;
    print ftos(ncheck, " (of %*.*lf total)", 1, 0);
endif;
print "-----------------------------------------------------------";
