/*
** a2_preflight.e -- checks run before any A2 job (protocol
** dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md draft v2.1, sections 6.4, 7.1
** and 7.2). run_a2.ps1 runs it at the start of every invocation and stops
** unless it prints ALL N CHECKS PASSED. No study seed is used: the truth
** does not depend on the data seed, and the data draws below use the
** harness-test block (97,000,000 + 10,000 k).
**
** For every design k = 1..10 of section 6.2 (A1-T250 = D01 spec, T = 250):
**   M  (7.1, binding) bRaw_true = trueParams without the n-th gamma row and
**      the n-th column; _quaidsDirectFull(bRaw_true) == trueParams,
**      atol 1e-12, rtol 0;
**   E  (7.2) the true income elasticities and compensated own-price
**      elasticities from _a2Targets() are within 0.001 of
**      dev/DGP_CATALOGUE.md section 6 (3-decimal values);
**   A  (7.2) identities of the target map at the truth, 1e-12: Engel and
**      Cournot aggregation, homogeneity, Slutsky symmetry of w_i epsc_ij,
**      compensated homogeneity; and w_i = 1/N at P0 (not D17, k = 10);
**   B  (6.4) _quaidsDGPShareBounds: guaranteed lower bound > 0 and upper
**      bound < 1 for every good;
** and once:
**   O  the structural target order of _a2Targets() (alpha, d, gamma upper,
**      beta, rho) on D01's truth;
**   INFO (7.1, descriptive) an MVP fit on the tiny-noise variant of D01
**      (spec field 9 = 1e-6, field 8 = 0, seed 5): max|bFull - trueParams|.
** Run from this directory: tgauss -b -x a2_preflight.e
*/
new;
#include a2_includes.inc;

struct quaidsControl aCtl;
struct _quaidsSymMvpOut mOut;
aCtl = quaidsControlCreate;
aCtl.linear = 1;
aCtl.homogenous = 1;
nfail = 0;
ncheck = 0;

proc (2) = _pfCheck(name, ok, nfail, ncheck);
    if ok;
        print "PASS " $+ name;
    else;
        print "FAIL " $+ name;
        nfail = nfail + 1;
    endif;
    retp(nfail, ncheck + 1);
endp;

/* dev/DGP_CATALOGUE.md section 6, by catalogue id: income | comp. own-price */
proc (2) = _pfCatalogueElas(id);
    local inc, own;
    if id == 1 or id == 6 or id == 10 or id == 11 or id == 21 or id == 22;
        inc = 0.863|0.853|1.228|0.905|1.150;
        own = -0.744|-0.818|-0.767|-0.814|-0.695;
    elseif id == 15;
        inc = 0.863|0.853|1.228|0.905|1.150;
        own = -0.163|-0.446|-0.169|-0.251|-0.793;
    elseif id == 16;
        inc = 0.863|0.853|1.228|0.905|1.150;
        own = -0.068|-0.351|-0.074|-0.121|-0.377;
    elseif id == 17;
        inc = 0.697|0.960|1.063|0.974|1.041;
        own = -0.851|-0.763|-0.750|-0.761|-0.729;
    else;
        errorlog "_pfCatalogueElas: no catalogue values for this id";
        end;
    endif;
    retp(inc, own);
endp;

k = 1;
do while k <= 10;
    kk = ftos(k, "%*.*lf", 1, 0);
    mu = _a2Mu(k);
    { w, d, lnp, totexp, z, tp } = _a2Draw(k, 97000000 + 10000*k);
    n = cols(tp);
    n1 = n - 1;
    nI = rows(tp) - n - 2;          /* intercept rows (constant + d) */

    /* M: inverse of _quaidsDirectFull, then the forward map */
    keep = seqa(1, 1, rows(tp));
    keep = selif(keep, keep ./= nI + n);       /* drop the n-th gamma row */
    raw = tp[keep, 1:n1];
    eM = maxc(maxc(abs(_quaidsDirectFull(raw, nI) - tp)));
    { nfail, ncheck } = _pfCheck("M k" $+ kk $+ " _quaidsDirectFull(bRaw_true) == trueParams (atol 1e-12; max diff "
        $+ ftos(eM, "%*.*e", 1, 2) $+ ")", eM <= 1e-12, nfail, ncheck);

    /* E: catalogue elasticities */
    t = _a2Targets(tp, mu);
    eta = t[36:40];
    ec = reshape(t[66:90], n, n);
    { inc, own } = _pfCatalogueElas(_a2CatalogueId(k));
    eE = maxc(abs(eta - inc)|abs(diag(ec) - own));
    { nfail, ncheck } = _pfCheck("E k" $+ kk $+ " true income and compensated own-price elasticities within 0.001 of the catalogue (max diff "
        $+ ftos(eE, "%*.*lf", 1, 5) $+ ")", eE <= 0.001, nfail, ncheck);

    /* A: identities of the target map */
    ws = tp[1, .]' + tp[rows(tp)-1, .]'*mu;
    eu = reshape(t[41:65], n, n);
    okA = abs(sumc(ws) - 1) <= 1e-12 and abs(ws'eta - 1) <= 1e-12 and maxc(abs(eu'ws + ws)) <= 1e-12
        and maxc(abs(sumc(eu') + eta)) <= 1e-12 and maxc(maxc(abs(ws.*ec - (ws.*ec)'))) <= 1e-12
        and maxc(abs(sumc(ec'))) <= 1e-12;
    if k /= 10;
        okA = okA and maxc(abs(ws - 1/n)) <= 1e-12;
    endif;
    { nfail, ncheck } = _pfCheck("A k" $+ kk $+ " target-map identities at the truth (Engel, Cournot, homogeneity, Slutsky symmetry; w = 1/N except D17)",
        okA, nfail, ncheck);

    /* B: guaranteed share bounds */
    bnd = _quaidsDGPShareBounds(_a2Spec(k));
    { nfail, ncheck } = _pfCheck("B k" $+ kk $+ " guaranteed share bounds in (0, 1): [" $+ ftos(minc(bnd[1, .]'), "%*.*lf", 1, 4)
        $+ ", " $+ ftos(maxc(bnd[2, .]'), "%*.*lf", 1, 4) $+ "]", minc(bnd[1, .]') > 0 and maxc(bnd[2, .]') < 1, nfail, ncheck);
    k = k+1;
endo;

/* O: structural target order on D01's truth */
{ w, d, lnp, totexp, z, tp } = _a2Draw(1, 97010000);
t = _a2Targets(tp, _a2Mu(1));
ga = tp[3:7, .];
okO = t[1:5] == tp[1, .]' and t[6:10] == tp[2, .]' and t[11] == ga[1, 1] and t[15] == ga[1, 5]
    and t[16] == ga[2, 2] and t[25] == ga[5, 5] and t[26:30] == tp[8, .]' and t[31:35] == tp[9, .]';
{ nfail, ncheck } = _pfCheck("O structural target order (alpha, d, gamma upper, beta, rho)", okO, nfail, ncheck);

/* INFO: tiny-noise MVP fit, D01 with field 9 = 1e-6, field 8 = 0, seed 5 */
{ w0, d0, lnp0, x0, z0, tp0 } = _a2DrawNoiseless(1, 5, 1e-6);
mOut = _quaidsSymMvpFit(w0, d0, lnp0, x0, z0, aCtl);
e2 = miss(0, 0);
if mOut.ok == 1;
    e2 = maxc(maxc(abs(mOut.bFull - tp0)));
endif;
print "INFO tiny-noise D01 (field 9 = 1e-6, field 8 = 0, seed 5): MVP ok " $+ ftos(mOut.ok, "%*.*lf", 1, 0)
    $+ "  max|bFull - trueParams| = " $+ ftos(e2, "%*.*e", 1, 3);

if nfail == 0;
    print "ALL " $+ ftos(ncheck, "%*.*lf", 1, 0) $+ " CHECKS PASSED";
else;
    print "" $+ ftos(nfail, "%*.*lf", 1, 0) $+ " CHECKS FAILED";
endif;
