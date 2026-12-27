/*
** quaids_exog_replicate_test.e
**
** Stage O13 (owner decision O13, dev/experiments/dc2_exogenous/README.md
** section 5 item 6): quaidsReplicateWeightFit() in the exogenous-
** expenditure mode, against docs/command-reference/
** quaidsReplicateWeightFit.md ("the mode is read from aCtl, every
** replicate refits in that mode without running the auxiliary endogeneity
** test, and the exogenous-mode warning is printed once per call").
**
** Independent check: the replicate covariance is rebuilt by hand from
** direct exogenous quaidsFit() calls with each replicate-weight column,
** V = sum_r c_r vec(b_r - b) vec(b_r - b)' (the documented formula), for
** JK1 delete-one-group weights, with and without a base weight, and with
** and without instruments. Replicate refits with zero-weight rows keep the
** known LA-AIDS limitation (the Stone index uses unweighted mean shares;
** PROJECT_STATUS.md); the hand refits use the same quaidsFit, so the check
** is about the replicate machinery, not that limitation.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_exog_replicate_test.e
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src
#include ../src/quaidswelfare.src
#include ../src/quaidsrobust.src
#include ../src/quaidsendog.src
#include ../src/quaidsreplicate.src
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

proc (1) = countInFile(fname, needle);
    local s, k, c;
    s = getf(fname, 0);
    c = 0;
    k = strindx(s, needle, 1);
    do while k > 0;
        c = c + 1;
        k = strindx(s, needle, k + 1);
    endo;
    retp(c);
endp;

/* V by hand from direct exogenous refits with each replicate column */
proc (2) = handReplicate(w, intcpt, prices, totexp, struct quaidsControl aCtl, repW, scale, bFull);
    local R, i, d, V, bR;
    struct quaidsOut q;
    R = cols(repW);
    V = 0;
    bR = zeros(R, rows(bFull)*cols(bFull));
    i = 1;
    do while i <= R;
        q = quaidsFit(w, intcpt, prices, totexp, 0, aCtl, repW[., i]);
        bR[i, .] = vec(q.bestB)';
        d = vec(q.bestB - bFull);
        V = V + scale*(d*d');
        i = i + 1;
    endo;
    retp(V, bR);
endp;

{ w, intcpt, prices, totexp, instr, trueP } = _quaidsSyntheticDGP(600, 77, 0, 0);
tobs = rows(w);
nG = 12;
grp = ceil(seqa(1, 1, tobs)/(tobs/nG));
repW = zeros(tobs, nG);
gi = 1;
do while gi <= nG;
    repW[., gi] = (grp ./= gi)*nG/(nG-1);
    gi = gi + 1;
endo;
scale = (nG-1)/nG;
rndseed 6161;
wt = 0.5 + rndu(tobs, 1);

aCtl = quaidsControlCreate();
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
aCtl.linear = 1; aCtl.maxiter = 1; aCtl.homogenous = 1;

q = quaidsFit(w, intcpt, prices, totexp, 0, aCtl);
rp = quaidsReplicateWeightFit(w, intcpt, prices, totexp, 0, aCtl, repW, scale, method="JK1");
{ vH, bRH } = handReplicate(w, intcpt, prices, totexp, aCtl, repW, scale, q.bestB);
call check(rp.nCompleted == nG and rp.nFailed == 0 and maxAbs(rp.b, q.bestB) == 0 and rows(rp.b) == rows(q.bestB),
    "exogenous JK1 replicate fit: all replicates complete; b is the exogenous bestB (no u row)");
call check(maxAbs(rp.bReplicate, bRH) < 1e-12 and maxAbs(rp.v, vH) < 1e-12*maxc(abs(diag(vH))),
    "exogenous JK1 replicate covariance equals sum_r c vec(b_r - b) vec(b_r - b)' from direct exogenous refits, by hand");
call check(maxAbs(rp.se, reshape(sqrt(diag(rp.v)), cols(rp.b), rows(rp.b))') == 0 and rows(rp.v) == rows(q.bestV),
    "exogenous replicate se are the reshaped sqrt(diag(v)); v is in bestB's basis");

rpZ = quaidsReplicateWeightFit(w, intcpt, prices, totexp, instr, aCtl, repW, scale, method="JK1");
call check(maxAbs(rpZ.b, rp.b) == 0 and maxAbs(rpZ.v, rp.v) == 0,
    "exogenous replicate fit: identical with and without instruments (instruments not used in estimation)");

/* base weight */
qW = quaidsFit(w, intcpt, prices, totexp, 0, aCtl, wt);
rpW = quaidsReplicateWeightFit(w, intcpt, prices, totexp, 0, aCtl, repW, scale, weight=wt, method="JK1");
{ vHW, bRHW } = handReplicate(w, intcpt, prices, totexp, aCtl, repW, scale, qW.bestB);
call check(rpW.weighted == 1 and maxAbs(rpW.b, qW.bestB) == 0 and maxAbs(rpW.v, vHW) < 1e-12*maxc(abs(diag(vHW))),
    "exogenous replicate fit with a base weight: b is the weighted exogenous fit; v by hand around it");

/* identical replicate weights: exactly zero covariance */
rpI = quaidsReplicateWeightFit(w, intcpt, prices, totexp, 0, aCtl, ones(tobs, 4), 1, method="identical");
call check(maxc(maxc(abs(rpI.v))) == 0 and maxc(maxc(rpI.se)) == 0,
    "exogenous replicate weights identical to the base weight give an exactly zero covariance");

/* iterated AIDS, exogenous, few replicates */
aCtlA = quaidsControlCreate();
aCtlA = quaidsSetExpenditureMode(aCtlA, "exogenous");
aCtlA.linear = 1; aCtlA.maxiter = 200; aCtlA.homogenous = 1; aCtlA.err = 1e-6;
qA = quaidsFit(w, intcpt, prices, totexp, 0, aCtlA);
repA = repW[., 1:3];
rpA = quaidsReplicateWeightFit(w, intcpt, prices, totexp, 0, aCtlA, repA, scale);
{ vHA, bRHA } = handReplicate(w, intcpt, prices, totexp, aCtlA, repA, scale, qA.bestB);
call check(qA.converged == 1 and rpA.nCompleted == 3 and maxAbs(rpA.b, qA.bestB) == 0
    and maxAbs(rpA.v, vHA) < 1e-12*maxc(abs(diag(vHA))),
    "exogenous iterated AIDS replicate fit: v equals the hand formula from direct exogenous refits");

/* printQuaidsReplicateWeight does not leak its format; one warning per call */
output file = exog_rep_probe1.txt reset;
rpP = quaidsReplicateWeightFit(w, intcpt, prices, totexp, instr, aCtl, repW, scale);
output off;
output file = exog_rep_probe2.txt reset;
rpP = quaidsReplicateWeightFit(w, intcpt, prices, totexp, 0, aCtl, repW, scale, weight=wt);
/* format set explicitly (the printers end with format /rd 16,8), marker
   compared before and after, independent of GAUSS's start-up default */
format /rd 16,8;
print "MARKA:" 3.14159265;
call printQuaidsReplicateWeight(rpP);
print "MARKB:" 3.14159265;
output off;
c1 = countInFile("exog_rep_probe1.txt", "WARNING: log total expenditure treated as EXOGENOUS");
c1t = countInFile("exog_rep_probe1.txt", "Endogeneity test: chi2(");
c2 = countInFile("exog_rep_probe2.txt", "WARNING: log total expenditure treated as EXOGENOUS");
c2u = countInFile("exog_rep_probe2.txt", "exogeneity is UNTESTED");
s2 = getf("exog_rep_probe2.txt", 0);
c2m = strindx(s2, "MARKB:", 1) > 0 and strsect(s2, strindx(s2, "MARKA:", 1) + 6, 18) $== strsect(s2, strindx(s2, "MARKB:", 1) + 6, 18);
call deleteFile("exog_rep_probe1.txt"); call deleteFile("exog_rep_probe2.txt");
print "warnings: replicate with instruments " c1 " (R = " nG ") replicate weighted instr=0 " c2;
call check(c1 == 1 and c1t == 1, "exogenous replicate fit with instruments: exactly one warning per call (with the test), none per replicate");
call check(c2 == 1 and c2u == 1, "exogenous weighted replicate fit, instr = 0: exactly one (untested) warning per call");
call check(c2m == 1, "printQuaidsReplicateWeight on an exogenous result does not leak its format to a later print");

print;
print "-----------------------------------------------------------";
if nfail == 0;
    print ftos(ncheck, "EXOGENOUS REPLICATE TEST: ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print ftos(nfail, "EXOGENOUS REPLICATE TEST: %*.*lf CHECKS FAILED", 1, 0);;
    print ftos(ncheck, " (of %*.*lf total)", 1, 0);
endif;
print "-----------------------------------------------------------";
