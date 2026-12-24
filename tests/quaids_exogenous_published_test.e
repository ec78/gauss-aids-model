/*
** quaids_exogenous_published_test.e
**
** D-C2.3 external checks on Blanciforti86 rows 1-32
** (tests/fixtures/published/blanciforti86_food32.csv), design section 7.2.
** Reference numbers: tests/fixtures/published/generate_r_exogenous_reference.R
** (R micEconAids/systemfit/car) and python_exogenous_reference_check.py
** (numpy/statsmodels); their printed output is committed next to them.
**
** What agrees and why:
**  - Exogenous LA-AIDS, homogeneity + symmetry: GAUSS's minimum-distance
**    symmetric estimate equals restricted SUR whose residual covariance
**    comes from the homogeneity-only OLS (systemfit, residCovRestricted =
**    FALSE, noDfCor) -- coefficients and SEs to 1e-9 (section A2).
**    micEconAids aidsEst() as shipped takes the residual covariance from
**    the symmetry-restricted OLS instead (A1), a different SUR weight;
**    that comparison is close (5e-3), not exact.
**  - Exogenous LA-AIDS, no restrictions: OLS per equation (A3), 1e-9.
**  - Exogenous iterated AIDS, no restrictions: micEconAids IL (B1), same
**    fixed point, 1e-8. With homogeneity + symmetry there is no external
**    reference: micEconAids IL imposes symmetry inside every iteration,
**    GAUSS by minimum distance after the iteration -- different estimators.
**  - Endogeneity test, LA-AIDS, no restrictions: u coefficients equal OLS
**    with the first-stage residual added (R C2 / Python), 1e-9; the Wald
**    statistic on qOut.bestV equals an independent numpy implementation of
**    the generated-regressor-corrected covariance (24.9032733587), 1e-7
**    relative. The plain SUR Wald (98.379, R and Python agree) is larger:
**    with rho far from 0 the correction term is large; under H0 it vanishes.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_exogenous_published_test.e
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

proc (1) = maxAbs(a, b);
    retp(maxc(maxc(abs(a - b))));
endp;

data = loadd("fixtures/published/blanciforti86_food32.csv");
w = data[., "wFood1" "wFood2" "wFood3" "wFood4"];
prices = ln(data[., "pFood1" "pFood2" "pFood3" "pFood4"]);
totexp = ln(data[., "xFood"]);
instr = ln(data[., "xAgg"]);

aCtl = quaidsControlCreate();
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
aCtl.linear = 1;
aCtl.maxiter = 1;
aCtl.homogenous = 1;
q = quaidsFit(w, 0, prices, totexp, 0, aCtl);

/* A2: rows const, rp1, rp2, rp3, lxr; columns equations 1..3 */
a2 = { -0.259163659539 0.117693412765 0.271043133507,
        0.0980646100101 -0.143488635378 -0.00996838829681,
       -0.143488635378 0.16035567666 0.00129336540581,
       -0.00996838829683 0.00129336540581 0.0155019077551,
        0.330661458146 0.0509668919674 -0.0803019422372 };
a2se = { 0.065658195989 0.0546779345437 0.030195367816,
         0.0187926235112 0.013867889069 0.00829338535356,
         0.013867889069 0.026537569198 0.0155529730251,
         0.00829338535356 0.0155529730251 0.0140081078688,
         0.0384283082031 0.0317122430188 0.0175472106608 };
call check(maxAbs(q.symcB[1:5, 1:3], a2) < 1e-9,
    "exogenous LA-AIDS hom+sym: coefficients equal systemfit restricted SUR (hom-only residual covariance) to 1e-9");
call check(maxAbs(q.symcSE[1:5, 1:3], a2se) < 1e-9,
    "exogenous LA-AIDS hom+sym: standard errors equal systemfit SUR (noDfCor) to 1e-9");

/* A1: aidsEst as shipped (alpha, beta, gamma by row = equation) */
a1al = -0.259395700992|0.118029550252|0.272969103681|0.868397047059;
a1be = 0.330808271097|0.0507061073148|-0.0813337990439|-0.300180579368;
a1ga = { 0.0980747214108 -0.143215268707 -0.0106084480992 0.055748995395,
        -0.143215268707 0.158518729945 0.00452312575148 -0.0198265869897,
        -0.0106084480992 0.00452312575148 0.0127299474233 -0.00664462507567,
         0.055748995395 -0.0198265869897 -0.00664462507567 -0.0292777833296 };
call check(maxAbs(q.bestB[1, .]', a1al) < 5e-3 and maxAbs(q.bestB[6, .]', a1be) < 5e-3
    and maxAbs(q.bestB[2:5, .]', a1ga) < 5e-3,
    "exogenous LA-AIDS hom+sym: within 5e-3 of micEconAids aidsEst(LA, Ls, pxBase = 1:32) (different SUR residual covariance)");

/* A3: no restrictions */
aCtl.homogenous = 0;
q0 = quaidsFit(w, 0, prices, totexp, 0, aCtl);
a3al = -0.0517471903029|0.183436889794|0.245050649353;
a3be = 0.119830106468|-0.0254259712872|-0.063273362499;
a3ga = { 0.118652319188 -0.0480077757707 -0.0353038076922 0.000298151368392,
        -0.126421262417 0.150342840252 0.0445901464078 -0.0540075700872,
        -0.00486530618151 -0.0231893533943 0.0276106134115 -0.000515363124303 };
call check(maxAbs(q0.bestB[1, 1:3]', a3al) < 1e-9 and maxAbs(q0.bestB[6, 1:3]', a3be) < 1e-9
    and maxAbs(q0.bestB[2:5, 1:3]', a3ga) < 1e-9,
    "exogenous LA-AIDS no restrictions: equals micEconAids aidsEst(LA, hom = FALSE, sym = FALSE) eq. 1-3 to 1e-9");

/* B1: iterated, no restrictions */
aCtl.maxiter = 500;
aCtl.err = 1e-10;
qi = quaidsFit(w, 0, prices, totexp, 0, aCtl);
b1al = -0.049308685444|0.181728826033|0.243184864328;
b1be = 0.118682361294|-0.0242627571801|-0.0622207179627;
b1ga = { 0.0859741982594 -0.0464567791093 -0.022423852746 0.0184384568117,
        -0.119690038626 0.149566403427 0.0420798698169 -0.0575201717538,
         0.0122912253803 -0.0242255521441 0.0209177823275 -0.00993051480667 };
call check(maxAbs(qi.bestB[1, 1:3]', b1al) < 1e-8 and maxAbs(qi.bestB[6, 1:3]', b1be) < 1e-8
    and maxAbs(qi.bestB[2:5, 1:3]', b1ga) < 1e-8,
    "exogenous iterated AIDS no restrictions: equals micEconAids aidsEst(IL) eq. 1-3 to 1e-8");

/* C2: endogeneity test, LA-AIDS, no restrictions */
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
aCtl.homogenous = 0;
qIV = quaidsFit(w, 0, prices, totexp, instr, aCtl);
c2u = -0.287639521669|-0.387842112815|0.0777664261888;
call check(maxAbs(qIV.bestB[rows(qIV.bestB), 1:3]', c2u) < 1e-9,
    "IV LA-AIDS no restrictions: u coefficients equal OLS with the first-stage residual added (R/Python) to 1e-9");
{ st, pv, df } = quaidsExogeneityTest(qIV);
call check(df == 3 and abs(st/24.9032733587 - 1) < 1e-7,
    "endogeneity Wald on bestV equals the independent numpy generated-regressor-corrected Wald (24.9032733587) to 1e-7 rel.");
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
qEx = quaidsFit(w, 0, prices, totexp, instr, aCtl);
call check(qEx.endogTestValid == 1 and qEx.endogTestStat == st and qEx.endogTestPval == pv,
    "exogenous LA-AIDS: qOut.endogTestStat is exactly the IV fit's quaidsExogeneityTest (LA-AIDS auxiliary fit has no start)");

print;
print "-----------------------------------------------------------";
if nfail == 0;
    print ftos(ncheck, "EXOGENOUS PUBLISHED TEST: ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print ftos(nfail, "EXOGENOUS PUBLISHED TEST: %*.*lf CHECKS FAILED", 1, 0);;
    print ftos(ncheck, " (of %*.*lf total)", 1, 0);
endif;
print "-----------------------------------------------------------";
