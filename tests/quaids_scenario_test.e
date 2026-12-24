/*
** quaids_scenario_test.e
**
** D-C4.3 (dev/SCENARIO_ENGINE_DESIGN.md section 8.1): scenario builders
** and quaidsScenarioApply (I8 and the guards' happy paths), and
** quaidsHouseholdWelfareFit on LA-AIDS, AIDS and QUAIDS coefficients:
**   K1  Cobb-Douglas closed form (gamma = beta = lambda = 0), 1e-10 rel.
**   K2  path integral of the compensated share along the log-price path,
**       compensated shares found by root-finding ln V(e, p) = u0 (never
**       the closed-form e()), 40-node Gauss-Legendre, 1e-8 rel.
**   K3  EV by root-finding ln V(y, p0) = u1, 1e-10 rel.
**   I1  row h equals quaidsWelfareFit() at that household (LA-AIDS, AIDS,
**       QUAIDS), machine precision (1e-12 rel).
**   I5  zero scenario: CV, EV, CV1, CV2 and revenue are zero.
**   I8  ad valorem with rho = 1 equals the price scenario
**       d = ln(1+t1) - ln(1+t0); revenue at t0 = t1 is zero.
**   R1  household values against the independent Python reference
**       (tests/fixtures/scenario/scenario_reference_households.csv),
**       1e-8 rel.
**   Validity flags on constructed out-of-domain households.
**   T5  LA-AIDS alpha0 sensitivity reported (finiteness only).
**   T9  exogenous-mode fit (no u row): same household evaluation.
**   TVP alpha0 convention (design section 5): a TVP state recovered by
**       quaidsTVPStateToFullB() is a valid b with intcpt = 0 and
**       aCtl.linear = 1; the second-order term uses the same compensated
**       elasticities as quaidsTVPElasFit() under the same aCtl, so welfare
**       and TVP elasticities share one alpha0 (aCtl.alpha0). TVP estimation
**       itself has no alpha0 (fixed Stone index), so alpha0 is a caller
**       assumption exactly as for LA-AIDS (T5); sensitivity reported.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_scenario_test.e
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidstests.src
#include ../src/quaidswelfare.src
#include ../src/quaidsrobust.src
#include ../src/quaidsendog.src
#include ../src/quaidsdiagnostics.src
#include ../src/quaidsstability.src
#include ../src/quaidsworkflow.src
#include ../src/quaidsreplicate.src
#include ../src/quaidsscenario.src
#include ../src/quaidstvp.src
#include ../src/quaidstvpelas.src
#include quaidsscenariofixtures.src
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

/* max relative difference, |a-b| / max(|b|, floor) */
proc (1) = maxRel(a, b, flr);
    local va, vb, den;
    va = vec(a);
    vb = vec(b);
    den = abs(vb);
    den = den .* (den .> flr) + flr .* (den .<= flr);
    retp(maxc(abs(va - vb) ./ den));
endp;

/* ln V(x, p) from the model equations, rows of (Z, P, lnx) -- written
   independently of the code under test. */
proc (1) = lnVRows(b, nint, n, alpha0, Z, P, lnx, linear);
    local AL, G, be, la, a_p, b_p, lam;
    AL = Z*b[1:1+nint, .];
    G = b[2+nint:1+nint+n, .];
    be = b[2+nint+n, .];
    a_p = alpha0 + sumr(AL.*P) + .5*sumr((P*G).*P);
    b_p = exp(P*be');
    if linear;
        lam = 0;
    else;
        la = b[3+nint+n, .];
        lam = P*la';
    endif;
    retp(1./(b_p./(lnx - a_p) + lam));
endp;

/* Solves ln V(exp(y), p) = u for y by bisection (vectorized over rows),
   bracket [lo, hi], 200 halvings: machine precision. */
proc (1) = solveLnE(b, nint, n, alpha0, Z, P, u, lo, hi, linear);
    local it, mid, f;
    it = 1;
    do while it <= 200;
        mid = (lo + hi)/2;
        f = lnVRows(b, nint, n, alpha0, Z, P, mid, linear) - u;
        hi = mid .* (f .> 0) + hi .* (f .<= 0);
        lo = mid .* (f .<= 0) + lo .* (f .> 0);
        it = it + 1;
    endo;
    retp((lo + hi)/2);
endp;

/* Gauss-Legendre nodes and weights on [0, 1] (Golub-Welsch). */
proc (2) = gaussLegendre01(m);
    local k, bk, T, va, ve;
    k = seqa(1, 1, m-1);
    bk = k./sqrt(4*k^2 - 1);
    T = zeros(m, m);
    T[2:m, 1:m-1] = T[2:m, 1:m-1] + diagrv(zeros(m-1, m-1), bk);
    T = T + T';
    { va, ve } = eighv(T);
    retp((va + 1)/2, ve[1, .]'^2);
endp;

struct quaidsControl aL;
struct quaidsControl aA;
struct quaidsControl aQ;
struct quaidsControl aC;
struct quaidsControl aT;
struct quaidsControl aX;
struct quaidsScenario sc;
struct quaidsScenario scP;
struct quaidsScenario scH;
struct quaidsScenario scV;
struct quaidsScenario scVp;
struct quaidsScenario scV8;
struct quaidsScenario scS;
struct quaidsScenario scN;
struct quaidsHHWelfareOut hw;

hh = _qsfHouseholds();
H = rows(hh);
alpha0 = _qsfAlpha0();
intcpt = hh[., 7:8];
Z = ones(H, 1)~intcpt;
P0 = hh[., 9:12];
lnx = hh[., 13];
x = exp(lnx);
bA = _qsfParams(1);
bQ = _qsfParams(2);

aL = quaidsControlCreate();
aL.alpha0 = alpha0;
aL.linear = 1;
aL.maxiter = 1;
aA = aL;
aA.maxiter = 50;
aQ = aA;
aQ.linear = 0;

print "--- scenario builders and quaidsScenarioApply ---";
d = 0.10~0~0~0;
scP = quaidsScenarioPrice("p", d);
P1 = quaidsScenarioApply(scP, P0);
call check(maxc(maxc(abs(P1 - (P0 + d)))) == 0 and rows(P1) == H, "price scenario: P1 = P0 + d (common change)");
D = hh[., 14:17];
scH = quaidsScenarioPrice("hh", D);
call check(maxc(maxc(abs(quaidsScenarioApply(scH, P0) - (P0 + D)))) == 0, "price scenario: household-specific H x n change");
t0 = 0~.2~.2~0;
t1 = .2~.2~.25~0;
scV = quaidsScenarioAdValorem("vat", t0, t1);
scVp = quaidsScenarioPrice("vat as price", ln(1+t1) - ln(1+t0));
call check(maxc(maxc(abs(quaidsScenarioApply(scV, P0) - quaidsScenarioApply(scVp, P0)))) == 0, "I8: ad valorem rho = 1 equals price scenario ln(1+t1) - ln(1+t0)");
scV8 = quaidsScenarioAdValorem("vat .8", t0, t1, rho=.8);
call check(maxc(maxc(abs(quaidsScenarioApply(scV8, P0) - P0 - .8*(ln(1+t1) - ln(1+t0))))) < 1e-15, "ad valorem pass-through rho = .8 scales the log change");
scS = quaidsScenarioSpecific("sugar", zeros(1, 4), .05~0~0~.1);
call check(maxc(maxc(abs(quaidsScenarioApply(scS, P0) - ln(exp(P0) + (.05~0~0~.1))))) < 1e-15, "specific tax: P1 = ln(exp(P0) + tau1 - tau0)");
scN = quaidsScenarioNewPrices("new", P0 + d);
call check(maxc(maxc(abs(quaidsScenarioApply(scN, P0) - (P0 + d)))) == 0, "newprices scenario returns the given P1");
call check(scV.kind $== "advalorem" and scS.kind $== "specific" and scP.kind $== "price" and scN.kind $== "newprices", "scenario kinds recorded");

print "--- R1: household values against the independent Python reference ---";
ref = csvReadM("fixtures/scenario/scenario_reference_households.csv", 2);
worst = 0;
worstRev = 0;
grpOk = 1;
grp = quaidsWeightedQuantileGroups(lnx, hh[., 6], 10);
m = 1;
do while m <= 2;
    if m == 1;
        b = bA;
        aC = aA;
    else;
        b = bQ;
        aC = aQ;
    endif;
    k = 1;
    do while k <= 5;
        sc = _qsfScenario(k, hh);
        hw = quaidsHouseholdWelfareFit(b, intcpt, P0, sc, lnx, aC);
        r = ref[((m-1)*5 + k - 1)*H + 1:((m-1)*5 + k)*H, .];
        call check(maxc(abs(r[., 3] - hh[., 1])) == 0, "reference rows aligned (model " $+ ftos(m, "%*.*lf", 1, 0) $+ ", S" $+ ftos(k, "%*.*lf", 1, 0) $+ ")");
        worst = maxc(worst | maxRel(hw.cv~hw.ev~hw.cv1~hw.cv2, r[., 5:8], 1e-300));
        if k == 3 or k == 4;
            worstRev = maxc(worstRev | maxRel(hw.revenue~hw.excessBurden, r[., 9:10], 1e-300));
        endif;
        grpOk = grpOk and maxc(abs(grp - r[., 4])) == 0;
        k = k + 1;
    endo;
    m = m + 1;
endo;
print "" $+ "   max relative difference cv/ev/cv1/cv2: " $+ ftos(worst, "%*.*le", 1, 3);
print "" $+ "   max relative difference revenue/excess burden: " $+ ftos(worstRev, "%*.*le", 1, 3);
call check(worst < 1e-8, "R1: CV, EV, CV1, CV2 agree with the Python reference (1e-8 rel), aids and quaids, S1-S5");
call check(worstRev < 1e-8, "R1: revenue and excess burden agree with the Python reference (1e-8 rel)");
call check(grpOk, "R1: weighted decile groups identical to the Python reference");

print "--- K1: Cobb-Douglas closed form ---";
bCD = bQ;
bCD[4:9, .] = zeros(6, 4);
scK = quaidsScenarioPrice("S2", .05~-.03~.08~0);
P1 = quaidsScenarioApply(scK, P0);
ad = sumr((Z*bCD[1:3, .]) .* (P1 - P0));
hwCD = quaidsHouseholdWelfareFit(bCD, intcpt, P0, scK, lnx, aQ);
call check(maxRel(hwCD.cv, x.*(exp(ad) - 1), 1e-300) < 1e-10, "K1: QUAIDS formula, CV = x(exp(alpha_h'd) - 1)");
call check(maxRel(hwCD.ev, x.*(1 - exp(-ad)), 1e-300) < 1e-10, "K1: QUAIDS formula, EV = x(1 - exp(-alpha_h'd))");
hwCDl = quaidsHouseholdWelfareFit(bCD[1:8, .], intcpt, P0, scH, lnx, aA);
adH = sumr((Z*bCD[1:3, .]) .* D);
call check(maxRel(hwCDl.cv, x.*(exp(adH) - 1), 1e-300) < 1e-10 and maxRel(hwCDl.ev, x.*(1 - exp(-adH)), 1e-300) < 1e-10, "K1: AIDS formula, household-specific changes");

print "--- K2/K3: path integral and root-finding (40 households) ---";
sel = seqa(1, 50, 40);
{ nodes, wts } = gaussLegendre01(40);
call check(abs(sumc(wts) - 1) < 1e-14 and abs(wts'(nodes^3) - .25) < 1e-14, "Gauss-Legendre 40-node rule integrates t^3 on [0,1] exactly");
m = 1;
do while m <= 2;
    if m == 1;
        b = bA;
        aC = aA;
        lab = "AIDS";
    else;
        b = bQ;
        aC = aQ;
        lab = "QUAIDS";
    endif;
    sc = _qsfScenario(2, hh);
    hw = quaidsHouseholdWelfareFit(b, intcpt, P0, sc, lnx, aC);
    Zs = Z[sel, .];
    p0s = P0[sel, .];
    p1s = hw.P1[sel, .];
    lxs = lnx[sel];
    u0 = lnVRows(b, 2, 4, alpha0, Zs, p0s, lxs, aC.linear);
    integ = zeros(rows(sel), 1);
    j = 1;
    do while j <= 40;
        ps = p0s + nodes[j]*(p1s - p0s);
        lnEs = solveLnE(b, 2, 4, alpha0, Zs, ps, u0, lxs - 3, lxs + 3, aC.linear);
        wH = _qsSharesRows(b, 2, 4, alpha0, Zs, ps, lnEs, aC.linear);
        integ = integ + wts[j]*sumr(wH .* (p1s - p0s));
        j = j + 1;
    endo;
    cvPath = exp(lxs).*(exp(integ) - 1);
    call check(maxRel(hw.cv[sel], cvPath, 1e-300) < 1e-8, "K2 " $+ lab $+ ": closed-form CV equals the Shephard path integral (1e-8 rel)");
    u1 = lnVRows(b, 2, 4, alpha0, Zs, p1s, lxs, aC.linear);
    ly = solveLnE(b, 2, 4, alpha0, Zs, p0s, u1, lxs - 3, lxs + 3, aC.linear);
    call check(maxRel(hw.ev[sel], exp(lxs) - exp(ly), 1e-300) < 1e-10, "K3 " $+ lab $+ ": closed-form EV equals the root-finding EV (1e-10 rel)");
    m = m + 1;
endo;

print "--- I1: row h equals quaidsWelfareFit() ---";
sel = 1|7|333|1000|1999;
m = 1;
do while m <= 3;
    if m == 1;
        b = bA;
        aC = aL;
        lab = "LA-AIDS";
    elseif m == 2;
        b = bA;
        aC = aA;
        lab = "AIDS";
    else;
        b = bQ;
        aC = aQ;
        lab = "QUAIDS";
    endif;
    hw = quaidsHouseholdWelfareFit(b, intcpt, P0, _qsfScenario(3, hh), lnx, aC);
    call check(hw.model $== lab, "I1 " $+ lab $+ ": model label from aCtl");
    dmax = 0;
    i = 1;
    do while i <= rows(sel);
        h0 = sel[i];
        wO = quaidsWelfareFit(b, zeros(rows(b)*4, rows(b)*4), Z[h0, .]', P0[h0, .]', hw.P1[h0, .]', lnx[h0], aC);
        dmax = maxc(dmax | abs(wO.cv - hw.cv[h0])/abs(wO.cv) | abs(wO.ev - hw.ev[h0])/abs(wO.ev) | abs(wO.u0 - hw.u0[h0])/abs(wO.u0) | abs(wO.u1 - hw.u1[h0])/abs(wO.u1));
        i = i + 1;
    endo;
    call check(dmax < 1e-12, "I1 " $+ lab $+ ": household rows equal quaidsWelfareFit() CV/EV/u0/u1 (1e-12 rel)");
    m = m + 1;
endo;

print "--- I5: zero scenario ---";
sc0 = quaidsScenarioPrice("zero", zeros(1, 4));
hw0 = quaidsHouseholdWelfareFit(bQ, intcpt, P0, sc0, lnx, aQ);
call check(maxc(abs(hw0.cv1|hw0.cv2)) == 0, "I5: CV1 and CV2 exactly zero at p1 = p0");
call check(maxc(abs(hw0.cv|hw0.ev)./(x|x)) < 1e-13, "I5: CV and EV zero at p1 = p0 (to rounding, |CV|/x < 1e-13)");
print "" $+ "   largest |CV|/x at p1 = p0: " $+ ftos(maxc(abs(hw0.cv)./x), "%*.*le", 1, 3);
scT0 = quaidsScenarioAdValorem("t0 = t1", t1, t1);
hwT0 = quaidsHouseholdWelfareFit(bQ, intcpt, P0, scT0, lnx, aQ);
call check(maxc(abs(hwT0.revenue)) == 0 and maxc(abs(hwT0.cv1)) == 0, "I5/I8: revenue exactly zero at t0 = t1");
scSp0 = quaidsScenarioSpecific("tau0 = tau1", .05~0~0~.1, .05~0~0~.1);
hwSp0 = quaidsHouseholdWelfareFit(bA, intcpt, P0, scSp0, lnx, aA);
call check(maxc(abs(hwSp0.revenue)./x) < 1e-14, "I5: specific-tax revenue zero at tau0 = tau1 (to rounding: ln(exp(p0)) /= p0 in floating point)");

print "--- outputs, flags and invalid households ---";
hw = quaidsHouseholdWelfareFit(bQ, intcpt, P0, _qsfScenario(1, hh), lnx, aQ);
call check(hw.nobs == H and hw.n == 4 and hw.nint == 2 and hw.nInvalid == 0 and sumc(hw.valid) == H, "fixture households all valid (QUAIDS)");
call check(maxRel(hw.cvShare, hw.cv./x, 1e-300) < 1e-15 and maxRel(hw.evShare, hw.ev./x, 1e-300) < 1e-15, "cvShare and evShare are CV/x and EV/x");
call check(scalmiss(hw.revenue[1]) and scalmiss(hw.excessBurden[1]), "price scenario: revenue and excess burden missing");
call check(rows(hw.w0) == H and cols(hw.w0) == 4 and maxc(abs(sumr(hw.w0) - 1)) < 1e-12, "base shares w0 are H x n and add up");
hwP = quaidsHouseholdWelfareFit(bQ, intcpt, P0[1, .], _qsfScenario(1, hh), lnx, aQ);
hwP2 = quaidsHouseholdWelfareFit(bQ, intcpt, ones(H, 1)*P0[1, .], _qsfScenario(1, hh), lnx, aQ);
call check(maxc(abs(hwP.cv - hwP2.cv)) == 0, "a 1 x n P0 is broadcast to every household");
hwBU = quaidsHouseholdWelfareFit(bQ|(0.3~-.1~-.1~-.1), intcpt, P0, _qsfScenario(1, hh), lnx, aQ);
call check(maxc(abs(hwBU.cv - hw.cv)) == 0, "a trailing u row in b is ignored (bestB layout)");
hwC = quaidsHouseholdWelfareFit(bA, intcpt, P0, _qsfScenario(1, hh), lnx, aA, checkCurvature=1);
call check(hwC.curvatureChecked == 1 and hwC.nInvalidByReason[4] == 2, "checkCurvature flags the 2 AIDS households whose Slutsky matrix is not NSD (as the Python reference finds)");
hwQC = quaidsHouseholdWelfareFit(bQ, intcpt, P0, _qsfScenario(1, hh), lnx, aQ, checkCurvature=1);
call check(hwQC.nInvalid == 0, "checkCurvature: no QUAIDS household flagged (as the Python reference finds)");

/* Constructed invalid households: (1) ln x = a(p) (domain), (2) huge
   expenditure (non-finite), (3) shares outside [0,1]. */
lnxBad = lnx[1:5];
AL1 = Z[1, .]*bQ[1:3, .];
a01 = alpha0 + AL1*P0[1, .]' + .5*P0[1, .]*bQ[4:7, .]*P0[1, .]';
lnxBad[1] = a01;
lnxBad[2] = 800;
lnxBad[3] = alpha0 + 40;
hwI = quaidsHouseholdWelfareFit(bQ, intcpt[1:5, .], ones(5, 1)*P0[1, .], _qsfScenario(1, hh), lnxBad, aQ);
call check(hwI.invalidReason[1] == 1 and hwI.invalidReason[2] == 2 and hwI.invalidReason[3] == 3, "invalid households: reasons 1 (domain), 2 (non-finite), 3 (shares outside [0,1])");
call check(hwI.invalidReason[4] == 0 and hwI.invalidReason[5] == 0 and hwI.nInvalid == 3 and hwI.nInvalidByReason[1:3] == ones(3, 1), "invalid households: counts by reason, valid rows untouched");
call check(scalmiss(hwI.cv[1]) and scalmiss(hwI.ev[2]) and scalmiss(hwI.cv2[3]) and not scalmiss(hwI.cv[4]), "invalid households carry missing values");

print "--- T5: LA-AIDS alpha0 sensitivity (reported) ---";
aT = aL;
k = 0;
sens = {};
do while k <= 2;
    aT.alpha0 = alpha0 + 2*(k - 1);
    hwT = quaidsHouseholdWelfareFit(bA, intcpt, P0, _qsfScenario(3, hh), lnx, aT);
    sens = sens | (aT.alpha0~meanc(missrv(hwT.cv, 0))~hwT.nInvalid);
    k = k + 1;
endo;
print "   alpha0, mean CV, invalid households:";
print sens;
call check(_qsAllFinite(sens), "T5: alpha0 sensitivity of LA-AIDS CV is finite (reported, not asserted)");

print "--- T9: exogenous-mode fit (no u row) ---";
{ w, zi, pr, tx, instr, bTrue } = quaidsScenarioFixture(1, .01, 4321);
aL.alpha0 = 0;
aX = aL;
aX = quaidsSetExpenditureMode(aX, "exogenous");
qX = quaidsFit(w, zi, pr, tx, 0, aX);
call check(qX.converged == 1 and rows(qX.bestB) == 8, "exogenous LA-AIDS fit converges and bestB has no u row");
hwX = quaidsHouseholdWelfareFit(qX.bestB, zi, pr, _qsfScenario(1, hh), tx, aX);
call check(hwX.nInvalid == 0 and _qsAllFinite(hwX.cv~hwX.ev~hwX.cv2), "exogenous mode: household welfare evaluates unchanged");
qI = quaidsFit(w, zi, pr, tx, instr, aL);
hwIV = quaidsHouseholdWelfareFit(qI.bestB, zi, pr, _qsfScenario(1, hh), tx, aL);
call check(rows(qI.bestB) == 9 and maxRel(hwIV.cv, hwX.cv, 1e-300) < .05, "IV-mode fit (u row) gives household CV close to the exogenous fit on exogenous data");

print "--- TVP alpha0 convention ---";
struct quaidsControl aV;
n1 = 3;
gidx = _quaidsTVPGammaIndex(n1);
state = zeros(2*n1 + n1*(n1+1)/2, 1);
state[1:n1] = bA[1, 1:n1]';
state[n1+n1*(n1+1)/2+1:2*n1+n1*(n1+1)/2] = bA[8, 1:n1]';
i = 1;
do while i <= n1;
    j = 1;
    do while j <= n1;
        state[n1 + gidx[i, j]] = bA[3+i, j];
        j = j + 1;
    endo;
    i = i + 1;
endo;
bV = quaidsTVPStateToFullB(state, n1);
call check(rows(bV) == 6 and maxc(maxc(abs(bV - (bA[1, .]|bA[4:8, .])))) < 1e-15, "TVP: quaidsTVPStateToFullB() gives the (n+2) x n layout intercept | gamma | beta (no shifters)");
/* A Stone-index (TVP) state is on the alpha0 = 0 scale: intercepts
   alpha - alpha0*beta of the fixture's translog parameters. */
state[1:n1] = (bA[1, 1:n1] - alpha0*bA[8, 1:n1])';
bV = quaidsTVPStateToFullB(state, n1);
aV = quaidsControlCreate();
aV.linear = 1;
aV.maxiter = 1;
hwV = quaidsHouseholdWelfareFit(bV, 0, P0, _qsfScenario(2, hh), lnx, aV);
call check(hwV.nint == 0 and hwV.model $== "LA-AIDS" and hwV.nInvalid == 0 and _qsAllFinite(hwV.cv~hwV.ev), "TVP: Stone-scale b from the state, intcpt = 0, aCtl.linear = 1, aCtl.alpha0 = 0 (the quaidsTVPElasFit() convention): every household valid");
dV = 0;
sel = 3|500|1500;
i = 1;
do while i <= rows(sel);
    h0 = sel[i];
    { er, ep, epc } = quaidsTVPElasFit(state, n1, P0[h0, .]', lnx[h0], aV);
    rr = exp(hwV.P1[h0, .] - P0[h0, .]) - 1;
    c2 = x[h0]*(hwV.w0[h0, .]*rr' + .5*(hwV.w0[h0, .].*rr)*epc*rr');
    dV = maxc(dV | abs(c2 - hwV.cv2[h0])/abs(c2));
    i = i + 1;
endo;
call check(dV < 1e-12, "TVP: second-order CV uses the compensated elasticities of quaidsTVPElasFit() under the same aCtl (one alpha0)");
aV.alpha0 = alpha0;
hwV5 = quaidsHouseholdWelfareFit(bV, 0, P0, _qsfScenario(2, hh), lnx, aV);
print "" $+ "   TVP-style b, mean CV with alpha0 = 0: " $+ ftos(meanc(missrv(hwV.cv, 0)), "%*.*lf", 1, 4) $+ "; with alpha0 = " $+ ftos(alpha0, "%*.*lf", 1, 1) $+ ": " $+ ftos(meanc(missrv(hwV5.cv, 0)), "%*.*lf", 1, 4) $+ " (invalid households " $+ ftos(hwV.nInvalid, "%*.*lf", 1, 0) $+ " and " $+ ftos(hwV5.nInvalid, "%*.*lf", 1, 0) $+ ")";
/* A mismatched alpha0 is NOT detectable from the output here: the shift
   -alpha0*beta keeps every share in [0, 1], yet mean CV moves by about a
   quarter. alpha0 is a caller assumption that must match the deflator the
   coefficients were estimated with (0 for Stone-index fits). */
call check(hwV5.nInvalid == 0 and abs(meanc(hwV5.cv)/meanc(hwV.cv) - 1) > .1, "TVP: alpha0 mismatch is silent (all households valid) but material (mean CV moves > 10%): alpha0 must match the estimation deflator");
/* Review F2: the assumption is echoed and flagged, not enforced. */
call check(hwV.alpha0 == 0 and hwV.stoneAlpha0 == 0 and hwV5.alpha0 == alpha0 and hwV5.stoneAlpha0 == 1, "F2: alpha0 echoed in quaidsHHWelfareOut; stoneAlpha0 = 1 only for a Stone-index (maxiter = 1) evaluation at alpha0 /= 0");
incV5 = quaidsWelfareIncidence(hwV5, quaidsSurveyDesignCreate(hh[., 6]), 0);
call check(incV5.alpha0 == alpha0 and incV5.stoneAlpha0 == 1, "F2: alpha0 and the flag carried into quaidsIncidenceOut (printQuaidsIncidence prints a note)");
call printQuaidsIncidence(incV5);
aQ5 = quaidsControlCreate();
aQ5.alpha0 = alpha0;
aQ5.linear = 0;
hwQ5 = quaidsHouseholdWelfareFit(_qsfParams(2), hh[., 7:8], P0, _qsfScenario(2, hh), lnx, aQ5);
call check(hwQ5.alpha0 == alpha0 and hwQ5.stoneAlpha0 == 0, "F2: no flag for an iterated (QUAIDS) evaluation at alpha0 /= 0");

print;
if nfail == 0;
    print "" $+ "ALL " $+ ftos(ncheck, "%*.*lf", 1, 0) $+ " CHECKS PASSED";
else;
    print "" $+ ftos(nfail, "%*.*lf", 1, 0) $+ " CHECKS FAILED";
endif;
