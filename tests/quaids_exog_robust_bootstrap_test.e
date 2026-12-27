/*
** quaids_exog_robust_bootstrap_test.e
**
** Stage O13 (owner decision O13, dev/experiments/dc2_exogenous/README.md
** section 5 item 6): quaidsRobustBootstrapFit() in the exogenous-
** expenditure mode, against docs/command-reference/
** quaidsRobustBootstrapFit.md ("the mode is read from aCtl, every resample
** refits in that mode without running the auxiliary endogeneity test, and
** the exogenous-mode warning is printed once per call").
**
** Independent check: every bootstrap row is reproduced by hand -- the same
** documented resampling (rndseed seed; i.i.d. rows ceil(rndu(T,1)*T), or
** whole clusters drawn from unique(clusterId)), a direct exogenous
** quaidsFit() on the resample, and quaidsRobustFit()'s reduced basis.
** Kept small (B = 3 to 4, LA-AIDS) so it runs in seconds; listed with the
** bootstrap group in run_source_tests.ps1 (-SkipBootstrap).
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_exog_robust_bootstrap_test.e
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src
#include ../src/quaidsrobust.src
#include ../src/quaidsendog.src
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

/* one bootstrap row by hand: exogenous refit on rows idx, reduced basis */
proc (1) = handRow(w, intcpt, prices, totexp, struct quaidsControl aCtl, idx, wt);
    struct quaidsOut q;
    struct quaidsRobustOut r;
    if rows(wt) == 1;
        q = quaidsFit(w[idx, .], intcpt[idx, .], prices[idx, .], totexp[idx], 0, aCtl);
        r = quaidsRobustFit(q, w[idx, .], prices[idx, .], totexp[idx], aCtl);
    else;
        q = quaidsFit(w[idx, .], intcpt[idx, .], prices[idx, .], totexp[idx], 0, aCtl, wt[idx]);
        r = quaidsRobustFit(q, w[idx, .], prices[idx, .], totexp[idx], aCtl, 0, wt[idx]);
    endif;
    retp(vec(r.b)');
endp;

{ w, intcpt, prices, totexp, instr, trueP } = _quaidsSyntheticDGP(300, 41, 0, 0);
tobs = rows(w);
cl = ceil(seqa(1, 1, tobs)/10);
rndseed 1313;
wt = 0.5 + rndu(tobs, 1);

aCtl = quaidsControlCreate();
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
aCtl.linear = 1; aCtl.maxiter = 1; aCtl.homogenous = 1;

q = quaidsFit(w, intcpt, prices, totexp, 0, aCtl);
r = quaidsRobustFit(q, w, prices, totexp, aCtl);
rc = quaidsRobustFit(q, w, prices, totexp, aCtl, cl);

/* ---------------- i.i.d. rows ---------------- */
B = 3;
seed = 2027;
bs = quaidsRobustBootstrapFit(w, intcpt, prices, totexp, 0, aCtl, B, 0, seed);
call check(bs.nCompleted == B and bs.nFailed == 0 and maxAbs(bs.b, r.b) == 0 and maxAbs(bs.seRobust, r.se) == 0,
    "exogenous bootstrap (instr = 0): B completed; base b and closed-form robust se equal quaidsRobustFit on the exogenous fit");
rndseed seed;
hand = zeros(B, cols(bs.bBoot));
j = 1;
do while j <= B;
    idx = ceil(rndu(tobs, 1)*tobs);
    hand[j, .] = handRow(w, intcpt, prices, totexp, aCtl, idx, 0);
    j = j + 1;
endo;
call check(maxAbs(bs.bBoot, hand) < 1e-12 and maxAbs(bs.seBoot, reshape(stdc(hand), cols(r.b), rows(r.b))') < 1e-12,
    "exogenous i.i.d. bootstrap: every replicate equals an exogenous quaidsFit on the same resample, by hand");
bsZ = quaidsRobustBootstrapFit(w, intcpt, prices, totexp, instr, aCtl, B, 0, seed);
call check(maxAbs(bsZ.bBoot, bs.bBoot) == 0 and maxAbs(bsZ.seBoot, bs.seBoot) == 0,
    "exogenous bootstrap: identical replicates with and without instruments (instruments not used in estimation)");

/* ---------------- whole clusters ---------------- */
bc = quaidsRobustBootstrapFit(w, intcpt, prices, totexp, 0, aCtl, B, cl, seed);
call check(bc.nCompleted == B and bc.nClusters == 30 and maxAbs(bc.seRobust, rc.se) == 0,
    "exogenous cluster bootstrap: B completed, 30 clusters, closed-form CR1 se as quaidsRobustFit");
rndseed seed;
un = unique(cl, 1);
G = rows(un);
hand = zeros(B, cols(bc.bBoot));
j = 1;
do while j <= B;
    gDraw = un[ceil(rndu(G, 1)*G)];
    idx = selif(seqa(1, 1, tobs), cl .== gDraw[1]);
    gi = 2;
    do while gi <= G;
        idx = idx|selif(seqa(1, 1, tobs), cl .== gDraw[gi]);
        gi = gi + 1;
    endo;
    hand[j, .] = handRow(w, intcpt, prices, totexp, aCtl, idx, 0);
    j = j + 1;
endo;
call check(maxAbs(bc.bBoot, hand) < 1e-12,
    "exogenous cluster bootstrap: every replicate equals an exogenous quaidsFit on the same resampled clusters, by hand");

/* ---------------- weighted ---------------- */
qW = quaidsFit(w, intcpt, prices, totexp, 0, aCtl, wt);
rW = quaidsRobustFit(qW, w, prices, totexp, aCtl, 0, wt);
bw = quaidsRobustBootstrapFit(w, intcpt, prices, totexp, 0, aCtl, B, 0, seed, wt);
rndseed seed;
hand = zeros(B, cols(bw.bBoot));
j = 1;
do while j <= B;
    idx = ceil(rndu(tobs, 1)*tobs);
    hand[j, .] = handRow(w, intcpt, prices, totexp, aCtl, idx, wt);
    j = j + 1;
endo;
/* the bootstrap normalizes the weight before its base fit: equal to rounding */
call check(maxAbs(bw.b, rW.b) < 1e-12 and maxAbs(bw.seRobust, rW.se) < 1e-12 and maxAbs(bw.bBoot, hand) < 1e-10,
    "weighted exogenous bootstrap: base fit as weighted quaidsRobustFit; replicates equal weighted exogenous refits by hand");

/* ---------------- iterated AIDS ---------------- */
aCtlA = quaidsControlCreate();
aCtlA = quaidsSetExpenditureMode(aCtlA, "exogenous");
aCtlA.linear = 1; aCtlA.maxiter = 200; aCtlA.homogenous = 1; aCtlA.err = 1e-6;
qA = quaidsFit(w, intcpt, prices, totexp, instr, aCtlA);
ba = quaidsRobustBootstrapFit(w, intcpt, prices, totexp, instr, aCtlA, 2, 0, seed);
rA = quaidsRobustFit(qA, w, prices, totexp, aCtlA);
call check(qA.converged == 1 and ba.nCompleted == 2 and maxAbs(ba.b, rA.b) == 0 and rows(rA.b) == 1 + qA.nint + qA.n1 + 1,
    "exogenous iterated AIDS bootstrap: runs, base b equals quaidsRobustFit's reduced basis without a u row");

/* ---------------- one warning per call ---------------- */
output file = exog_boot_probe1.txt reset;
bP = quaidsRobustBootstrapFit(w, intcpt, prices, totexp, 0, aCtl, 4, cl, seed);
output off;
output file = exog_boot_probe2.txt reset;
bP = quaidsRobustBootstrapFit(w, intcpt, prices, totexp, instr, aCtl, 4, 0, seed, wt);
output off;
c1 = countInFile("exog_boot_probe1.txt", "WARNING: log total expenditure treated as EXOGENOUS");
c1u = countInFile("exog_boot_probe1.txt", "exogeneity is UNTESTED");
c2 = countInFile("exog_boot_probe2.txt", "WARNING: log total expenditure treated as EXOGENOUS");
c2t = countInFile("exog_boot_probe2.txt", "Endogeneity test: chi2(");
call deleteFile("exog_boot_probe1.txt"); call deleteFile("exog_boot_probe2.txt");
print "warnings: cluster bootstrap instr=0 " c1 " weighted bootstrap with instruments " c2;
call check(c1 == 1 and c1u == 1, "exogenous cluster bootstrap, instr = 0, B = 4: exactly one (untested) warning per call");
call check(c2 == 1 and c2t == 1, "exogenous weighted bootstrap with instruments, B = 4: exactly one warning per call, with the test");

print;
print "-----------------------------------------------------------";
if nfail == 0;
    print ftos(ncheck, "EXOGENOUS ROBUST BOOTSTRAP TEST: ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print ftos(nfail, "EXOGENOUS ROBUST BOOTSTRAP TEST: %*.*lf CHECKS FAILED", 1, 0);;
    print ftos(ncheck, " (of %*.*lf total)", 1, 0);
endif;
print "-----------------------------------------------------------";
