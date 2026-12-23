/*
** quaids_robust_test.e
**
** Milestone 20: validates quaidsRobustFit()/printQuaidsRobust()
** (src/quaidsrobust.src) -- heteroskedasticity-robust and cluster-robust
** standard errors for an already-fitted quaidsFit() result, generalizing
** the classic S.*.inv(gg) sandwich to a per-observation (robust) or
** per-cluster (cluster-robust) score aggregation, unified through one
** clusterId argument (0 = robust, a Tx1 group-label vector = cluster-
** robust with a CR1 correction).
**
** Checks, in order: (1) an EXTERNAL reference (0.6.1): on the published
** Blanciforti86 data, LA-AIDS and QUAIDS (aCtl.maxiter = 1) with
** aCtl.homogenous = 0, the HC1 and CR1 se match R sandwich::vcovHC/
** vcovCL (type "HC1") per equation to 1e-7 relative -- see
** tests/fixtures/published/generate_r_robust_reference.R; (2) a scale
** check against quaidsFit()'s own classical covariance (an independent
** code path) on a homoskedastic fixture; (3) the exact-identity
** regression guard that clusterId=0 and an explicit seqa(1,1,nobs)
** per-row cluster label give byte-identical output; (4) the reshape/
** cell-position regression guard; (5) shape/finiteness/non-negativity
** and robust-covariance propagation into shares/elasticities/welfare;
** and (6) on tests/quaidsfixtures.src's _quaidsClusterSyntheticDGP
** fixture (genuine within-cluster-correlated noise), the cluster-robust
** se is measurably larger than the naive (clusterId=0) se.
**
** History (0.6.1): up to 0.6.0 check (1) was a "fresh, independent
** hand-evaluation" that re-typed the shipped formula, including its
** gg = X'X/nobs bread and /nobs meat. That made v = nobs*Var(b-hat), so
** every robust SE was about sqrt(nobs) too large, and the hand check
** reproduced the same error instead of catching it. The resulting
** "robust se dramatically more conservative than classical se" was
** documented as a property of the simplified bread; it was the bug.
** With the fix, robust and classical se agree to sampling noise on a
** homoskedastic fixture (check 2).
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_robust_test.e
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidswelfare.src
#include ../src/quaidsrobust.src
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

/* --- Plain i.i.d. fixture: point-estimate cross-check, exact-identity
   regression guard, reshape regression guard, shape/finiteness. --- */

seed = 204;
tobs = 1000;
{ w, intcpt, prices, totexp, instr, trueParams } = _quaidsSyntheticDGP(tobs, seed, 1, 1);

aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 100;
aCtl.homogenous = 1;
aCtl.err = .0001;

qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
call check(qOut.converged == 1, "prerequisite quaidsFit() converged");

rOut = quaidsRobustFit(qOut, w, prices, totexp, aCtl, 0);

{ bRobustFull, vRobustFull } = quaidsRobustCovariance(qOut, rOut, aCtl);
call check(maxc(maxc(abs(bRobustFull - qOut.bestB))) == 0,
    "quaidsRobustCovariance returns qOut.bestB as the full-basis point estimate");
call check(rows(vRobustFull) == rows(qOut.bestV) and cols(vRobustFull) == cols(qOut.bestV),
    "quaidsRobustCovariance returns a covariance shaped like qOut.bestV");
call check(maxc(maxc(abs(vRobustFull - vRobustFull'))) < 1e-8,
    "quaidsRobustCovariance returns a symmetric full-basis covariance");

n = qOut.n;
n1 = qOut.n1;

/* 0.6.1: the pre-0.6.1 "fresh, independent hand-evaluation" that stood
   here re-typed the shipped formula (gg = X'X/nobs, meat / nobs), so it
   could not catch that formula giving nobs*Var(b-hat): every robust SE
   was sqrt(nobs) too large. It is replaced by (a) external R sandwich
   references on real published data and (b) a comparison against
   quaidsFit()'s own classical covariance, an independent code path. */

/* (a) External reference: R sandwich::vcovHC(type="HC1") and
   sandwich::vcovCL(type="HC1") per equation, Blanciforti86 (32 years,
   4 food groups), LA-AIDS / QUAIDS (aCtl.maxiter = 1), no restrictions
   (aCtl.homogenous = 0), log(xFood) treated by quaidsFit()'s control
   function with log(xAgg) as the instrument. R rebuilds every regressor
   (Stone index, first-stage residual u) from the raw CSV itself. Script:
   tests/fixtures/published/generate_r_robust_reference.R. Computed
   2026-12-23, R 4.5.0, sandwich 3.1.1. Rows: const, ln p1..ln p4, lx,
   [lx^2], u; columns: equations 1..4. Clusters: 8 blocks of 4
   consecutive years. */
dataB = loadd("fixtures/published/blanciforti86_food32.csv");
wB = dataB[., "wFood1" "wFood2" "wFood3" "wFood4"];
pricesB = ln(dataB[., "pFood1" "pFood2" "pFood3" "pFood4"]);
totexpB = ln(dataB[., "xFood"]);
instrB = ln(dataB[., "xAgg"]);
clB = floor((dataB[., "year"] - 1947)/4);

let seHC1R[7, 4] =
    7.861647133202e-02 7.739498107733e-02 6.817338590084e-02 7.313163400235e-02
    1.771326554489e-02 1.141124330312e-02 1.095105211658e-02 1.246501322393e-02
    4.636527814126e-02 3.834670825065e-02 3.034947477427e-02 3.417669110622e-02
    2.244383105628e-02 2.579472108427e-02 1.479097529785e-02 1.875057478892e-02
    2.844817791157e-02 2.189675640053e-02 1.917798724787e-02 2.273668264659e-02
    6.267920963403e-02 6.293898220244e-02 5.165089435234e-02 5.549778128732e-02
    1.024329981263e-01 9.486481798528e-02 6.470232490144e-02 7.807193044498e-02;
let seCR1R[7, 4] =
    7.634201700004e-02 4.674892111309e-02 6.091044482589e-02 9.006295348114e-02
    1.892614471882e-02 1.361844866870e-02 1.482155484163e-02 1.070036584402e-02
    2.795051843770e-02 3.669036392853e-02 2.857046405619e-02 3.454895194226e-02
    2.659591875411e-02 2.642351893091e-02 5.967250406675e-03 1.790910128980e-02
    2.063276002652e-02 1.517040876694e-02 2.463289080668e-02 2.126746020299e-02
    5.000376358442e-02 3.552889298152e-02 4.778448734732e-02 6.828949861867e-02
    4.343405717440e-02 6.183190385526e-02 5.358850840006e-02 8.855455559790e-02;
let seHC1Rq[8, 4] =
    2.482962412874e+00 2.424657142732e+00 1.931785409826e+00 2.332950798821e+00
    2.157959166743e-02 1.480161709483e-02 1.544244193410e-02 1.520341589526e-02
    4.535726159206e-02 4.249026044855e-02 3.444613349013e-02 3.898166679113e-02
    1.743325009986e-02 2.350188308838e-02 1.587946657024e-02 1.828304551085e-02
    1.663926788281e-02 2.276244054868e-02 1.502142684391e-02 2.477059781497e-02
    2.887587725252e+00 2.817960053908e+00 2.242874127758e+00 2.712214148296e+00
    8.394932176878e-01 8.175372384287e-01 6.497721774343e-01 7.860361073361e-01
    8.002543981882e-02 9.047098204072e-02 6.878230824727e-02 9.364382238255e-02;
let seCR1Rq[8, 4] =
    2.611650168295e+00 2.942074176933e+00 1.616114819524e+00 2.936011060584e+00
    2.441141987790e-02 1.932516897583e-02 1.750617315886e-02 1.790810266859e-02
    3.342986103025e-02 4.543254894505e-02 3.881797344320e-02 5.078188735815e-02
    1.277944401256e-02 1.878208490122e-02 1.318867306845e-02 1.913140570148e-02
    9.865770874701e-03 1.328635561996e-02 2.119073130021e-02 2.504752216346e-02
    3.053639945147e+00 3.427617020587e+00 1.859850396402e+00 3.399855765167e+00
    8.982393956524e-01 9.937085050174e-01 5.305252260100e-01 9.774257481416e-01
    5.501888982064e-02 7.036193836346e-02 6.436505613562e-02 1.244450689667e-01;

/* Relative tolerance: R prints 13 significant digits; the two
   implementations agree to ~1e-12 relative. 1e-7 leaves headroom for
   platform LAPACK differences while still failing on any real formula
   change (the pre-0.6.1 code is off by a factor of 30 to 100 here). */
tolRef = 1e-7;

aCtlB = quaidsControlCreate();
aCtlB.linear = 1;
aCtlB.maxiter = 1;
aCtlB.homogenous = 0;
qOutB = quaidsFit(wB, 0, pricesB, totexpB, instrB, aCtlB);
rOutB = quaidsRobustFit(qOutB, wB, pricesB, totexpB, aCtlB, 0);
rOutBc = quaidsRobustFit(qOutB, wB, pricesB, totexpB, aCtlB, clB);
call check(rows(rOutB.se) == 7 and cols(rOutB.se) == 4, "Blanciforti86 LA-AIDS hom=0: robust se is 7 x 4");
call check(maxc(maxc(abs(rOutB.se./seHC1R - 1))) < tolRef,
    "Blanciforti86 LA-AIDS hom=0: HC1 se matches R sandwich::vcovHC(type=HC1) per equation");
call check(maxc(maxc(abs(rOutBc.se./seCR1R - 1))) < tolRef,
    "Blanciforti86 LA-AIDS hom=0: CR1 se matches R sandwich::vcovCL(type=HC1) per equation");
call check(rOutBc.nClusters == 8, "Blanciforti86: 8 year-block clusters");

/* Robust coefficients are bestB's own (absolute-price, hom=0) basis:
   quaidsRobustCovariance() must be the identity expansion here. */
{ bFullB, vFullB } = quaidsRobustCovariance(qOutB, rOutB, aCtlB);
call check(maxc(maxc(abs(rOutB.b - qOutB.bestB))) == 0, "hom=0: rOut.b is exactly qOut.bestB");
call check(maxc(abs(sqrt(diag(vFullB))./vec(seHC1R) - 1)) < tolRef,
    "hom=0: quaidsRobustCovariance() keeps the R-matched HC1 variances");

aCtlBq = quaidsControlCreate();
aCtlBq.linear = 0;
aCtlBq.maxiter = 1;
aCtlBq.homogenous = 0;
qOutBq = quaidsFit(wB, 0, pricesB, totexpB, instrB, aCtlBq);
rOutBq = quaidsRobustFit(qOutBq, wB, pricesB, totexpB, aCtlBq, 0);
rOutBqc = quaidsRobustFit(qOutBq, wB, pricesB, totexpB, aCtlBq, clB);
call check(maxc(maxc(abs(rOutBq.se./seHC1Rq - 1))) < tolRef,
    "Blanciforti86 QUAIDS (maxiter=1) hom=0: HC1 se matches R sandwich::vcovHC(type=HC1)");
call check(maxc(maxc(abs(rOutBqc.se./seCR1Rq - 1))) < tolRef,
    "Blanciforti86 QUAIDS (maxiter=1) hom=0: CR1 se matches R sandwich::vcovCL(type=HC1)");

/* (b) Scale check against quaidsFit()'s own classical covariance, an
   independent code path. Homoskedastic i.i.d. fixture, exogenous
   expenditure (so the classical generated-regressor term is ~0), LA-AIDS
   hom=0, where both covariances belong to the SAME OLS point estimate in
   the SAME basis: HC1 and classical SE should agree up to sampling noise
   and the approximation error of fitting LA-AIDS to this fixture's
   translog-index DGP (observed ratios 0.95 to 1.38). Pre-0.6.1 the ratio
   was ~sqrt(1000) = 32. */
{ wH, intcptH, pricesH, totexpH, instrH, tpH } = _quaidsSyntheticDGP(tobs, seed, 0, 0);
aCtlH = quaidsControlCreate();
aCtlH.linear = 1;
aCtlH.maxiter = 1;
aCtlH.homogenous = 0;
qOutH = quaidsFit(wH, intcptH, pricesH, totexpH, instrH, aCtlH);
rOutH = quaidsRobustFit(qOutH, wH, pricesH, totexpH, aCtlH, 0);
seClassicalH = reshape(sqrt(diag(qOutH.bestV)), qOutH.n, rows(qOutH.bestB))';
ratio = rOutH.se./seClassicalH;
print "HC1 / classical se ratio (homoskedastic LA-AIDS hom=0):";
print ratio;
call check(minc(minc(ratio)) > 0.7 and maxc(maxc(ratio)) < 1.5,
    "homoskedastic fixture: HC1 se agrees with quaidsFit()'s classical se (no sqrt(T) inflation)");

/* Same comparison for the iterated homogeneous fit used above (the
   simplified bread omits the price-index Jacobian, so only the order of
   magnitude is asserted; pre-0.6.1 every ratio was ~30). */
seClassical = reshape(sqrt(diag(qOut.bestV)), n, rows(qOut.bestB))';
seClassical = seClassical[1:1+qOut.nint+n1, 1:n1]|seClassical[1+qOut.nint+n+1:rows(seClassical), 1:n1];
ratio = rOut.se./seClassical;
print "robust / classical se ratio (iterated AIDS hom=1):";
print ratio;
call check(minc(minc(ratio)) > 0.3 and maxc(maxc(ratio)) < 4,
    "iterated hom=1: robust se is the same order of magnitude as the classical se");

/* Exact-identity regression guard: clusterId=0 is the literal G=nobs
   special case of the cluster-robust formula. */
rOutExplicit = quaidsRobustFit(qOut, w, prices, totexp, aCtl, seqa(1, 1, tobs));
call check(maxc(maxc(abs(rOut.se - rOutExplicit.se))) == 0, "clusterId=0 and an explicit per-row seqa(1,1,nobs) label give byte-identical se");
call check(maxc(maxc(abs(rOut.v - rOutExplicit.v))) == 0, "clusterId=0 and an explicit per-row seqa(1,1,nobs) label give byte-identical v");
call check(rOut.nClusters == tobs, "clusterId=0: nClusters == nobs");

/* Reshape/cell-position regression guard -- written from day one. */
seCheck = reshape(sqrt(diag(rOut.v)), cols(rOut.b), rows(rOut.b))';
call check(maxc(maxc(abs(rOut.se - seCheck))) == 0, "se's cells are correctly positioned relative to v (reshape/transpose regression guard)");

/* Shape/finiteness/non-negativity. */
call check(rows(rOut.b) == rows(rOut.se) and cols(rOut.b) == cols(rOut.se), "rOut.se matches rOut.b's shape");
call check(cols(rOut.b) == n1, "rOut.b has n1 columns (equation n excluded, recovered via adding-up)");
call check(minc(minc(rOut.se)) >= 0, "rOut.se are all non-negative");
call check(sumc(sumc(rOut.se .== rOut.se)) == rows(rOut.se)*cols(rOut.se), "rOut.se contains no NaN/missing values");

nint = qOut.nint;
m_ = meanc(qOut.intcptFull~prices~totexp);
intcptMean = m_[1:1+nint];
pricesMean = m_[1+nint+1:1+nint+n];
totexpMean = m_[1+nint+n+1];

sharesClassical = quaidsSharesFit(qOut.bestB, qOut.bestV, intcptMean, pricesMean, totexpMean, aCtl);
sharesRobust = quaidsSharesFit(bRobustFull, vRobustFull, intcptMean, pricesMean, totexpMean, aCtl);
call check(maxc(abs(sharesRobust.w - sharesClassical.w)) == 0,
    "robust covariance propagation leaves predicted share point estimates unchanged");
call check(maxc(abs(sharesRobust.se - sharesClassical.se)) > 1e-8,
    "robust covariance propagation changes predicted share SE");

elasClassical = quaidsElasFit(qOut.bestB, qOut.bestV, intcptMean, pricesMean, totexpMean, aCtl);
elasRobust = quaidsElasFit(bRobustFull, vRobustFull, intcptMean, pricesMean, totexpMean, aCtl);
call check(maxc(abs(elasRobust.er - elasClassical.er)) == 0 and maxc(maxc(abs(elasRobust.ep - elasClassical.ep))) == 0,
    "robust covariance propagation leaves elasticity point estimates unchanged");
call check(maxc(abs(elasRobust.ser - elasClassical.ser)) > 1e-8,
    "robust covariance propagation changes income elasticity SE");

pricesPt1 = pricesMean;
pricesPt1[1] = pricesPt1[1] + ln(1.05);

welfareClassical = quaidsWelfareFit(qOut.bestB, qOut.bestV, intcptMean, pricesMean, pricesPt1, totexpMean, aCtl);
welfareRobust = quaidsWelfareFit(bRobustFull, vRobustFull, intcptMean, pricesMean, pricesPt1, totexpMean, aCtl);
call check(welfareRobust.cv == welfareClassical.cv and welfareRobust.ev == welfareClassical.ev,
    "robust covariance propagation leaves welfare point estimates unchanged");
call check(abs(welfareRobust.seCV - welfareClassical.seCV) > 1e-8 or abs(welfareRobust.seEV - welfareClassical.seEV) > 1e-8,
    "robust covariance propagation changes welfare SE");

call printQuaidsRobust(rOut);
call check(1, "printQuaidsRobust() runs without error");


/* --- Cluster fixture: the core non-vacuous check -- ignoring genuine
   within-cluster correlation understates sampling variability. --- */

nClustersTrue = 40;
{ wc, intcptc, pricesc, totexpc, instrc, clusterId } = _quaidsClusterSyntheticDGP(tobs, seed, nClustersTrue);

qOutC = quaidsFit(wc, intcptc, pricesc, totexpc, instrc, aCtl);
call check(qOutC.converged == 1, "cluster-fixture quaidsFit() converged");

rOutNaive = quaidsRobustFit(qOutC, wc, pricesc, totexpc, aCtl, 0);

rOutCluster = quaidsRobustFit(qOutC, wc, pricesc, totexpc, aCtl, clusterId);

call check(rOutCluster.nClusters == nClustersTrue, "cluster fixture: nClusters matches the true number of clusters");
call check(meanc(meanc(rOutCluster.se)) > meanc(meanc(rOutNaive.se)), "cluster-robust se is measurably larger than the naive (per-row) se on genuinely clustered data");
call check(rOutCluster.se[1, 1] > rOutNaive.se[1, 1], "cluster-robust se exceeds naive se at a specific cell too (not just on average)");


print;
print "-----------------------------------------------------------";
if nfail == 0;
    print ftos(ncheck, "ROBUST/CLUSTER STANDARD ERROR TEST: ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print ftos(nfail, "ROBUST/CLUSTER STANDARD ERROR TEST: %*.*lf CHECKS FAILED", 1, 0);;
    print ftos(ncheck, " (of %*.*lf total)", 1, 0);
endif;
print "-----------------------------------------------------------";
