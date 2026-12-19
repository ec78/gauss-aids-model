/*
** quaidsstability_equiv_test.e -- PR-202 D3 exact-equivalence test
** (design section 11 "Promoting prototype code": a T1-style check that the
** private probe copy shipped in src/quaidsstability.src equals the frozen
** procs it was copied from).
**
** Every comparison is EXACT (missing-aware ==, no tolerance):
**   1. criterion core, residuals, scale and unpack vs
**      direct_objective.src _directObjCoreHomotopy(..., 1) and, for AIDS,
**      quaidsdirect.src _quaidsDirectCore;
**   2. the finite-difference Jacobian and one full LM run vs
**      _directLMHomotopyDiag(..., homotopy 1, faultMode 0);
**   3. the 16 starts vs d1_lib.src _d1AllStarts (both models) and
**      quaidsdirect.src _quaidsDirectAllStarts (AIDS);
**   4. critExact and fitted shares vs d1_lib.src _d1Crit;
**   5. the AIDS probe vs the frozen prototype _quaidsDirectFit (E2 L16);
**   6. the QUAIDS probe vs D1's L16 loop rebuilt from the frozen procs;
**   7. the cheap-tier tailRatio vs d1_lib.src _d1History.
** Development seeds only (AIDS 7 and 15, QUAIDS 14 and 10). Not shipped
** (dev/ is not in the release artifact). Wired into
** tests/run_source_tests.ps1 next to the direct-LM prototype tests.
**
** Run with the repository's tests/ directory as the working directory:
**   tgauss -b -x ..\dev\experiments\pr202_stability_d3\quaidsstability_equiv_test.e
*/
new;
library optmt;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src;
#include ../src/quaidsiv.src;
#include ../src/quaidselas.src;
#include ../src/quaidsslutzky.src;
#include ../src/quaids.src;
#include ../src/quaidsstability.src;
#include quaidsfixtures.src;
#include ../dev/experiments/convergence-anderson/direct_objective.src;
#include ../dev/experiments/convergence-anderson/pilot_lib.src;
#include ../dev/prototypes/aids_direct_lm/quaidsdirect.src;
#include ../dev/experiments/pr202_stability_d1/d1_lib.src;

ncheck = 0;
nfail = 0;
proc (0) = check(cond, label);
    ncheck = ncheck + 1;
    if cond;
        print "PASS  " $+ label;
    else;
        nfail = nfail + 1;
        print "FAIL  " $+ label;
    endif;
endp;

struct quaidsControl aCtl;
struct quaidsControl ctlStone;
struct quaidsOut stone;
struct quaidsOut qOut;
struct _quaidsDirectOut dOut;

cases = { 0 7, 0 15, 1 14, 1 10 };
k = 1;
do while k <= rows(cases);
    q = cases[k, 1];
    seed = cases[k, 2];
    tag = "m" $+ ftocv(q, 1, 0) $+ " seed " $+ ftocv(seed, 1, 0) $+ ": ";

    aCtl = quaidsControlCreate;
    aCtl.linear = 1-q;
    aCtl.maxiter = 100;
    aCtl.err = .0001;
    aCtl.homogenous = 1;
    { w, intcpt, prices, totexp, instr, trueParams } = _quaidsSyntheticDGP(3000, seed, q, 1);
    qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
    ctlStone = aCtl;
    ctlStone.maxiter = 1;
    stone = quaidsFit(w, intcpt, prices, totexp, instr, ctlStone);
    bStone = stone.homogB;
    intFull = stone.intcptFull;
    u = stone.u;
    ng = stone.ng;
    nGoods = cols(prices);
    n1 = nGoods-1;
    nIntFull = cols(intFull);

    /* 1. scale, unpack, core */
    sv = _quaidsStabScale(bStone, n1);
    call check(sv == _directObjScale(bStone, n1), tag $+ "1a scale vector identical");
    th = _directObjPack(qOut.homogB, n1)./sv;
    call check(_quaidsStabUnpack(th.*sv, ng, n1) == _directObjUnpack(th.*sv, ng, n1), tag $+ "1b unpack identical");
    starts = _d1AllStarts(bStone, nIntFull, n1, q);
    allSame = 1;
    s = 1;
    do while s <= 4;
        thS = _directObjPack(starts[(s-1)*ng+1:s*ng, .], n1)./sv;
        { f1, e1, r1 } = _quaidsStabCore(thS, w, intFull, prices, totexp, u, aCtl, ng, n1, n1, sv);
        { f2, e2, r2 } = _directObjCoreHomotopy(thS, w, intFull, prices, totexp, u, aCtl, ng, n1, sv, 1);
        allSame = allSame and _d1Same(f1, f2) and e1 == e2 and _d1Same(r1, r2);
        if q == 0;
            { f3, e3, r3 } = _quaidsDirectCore(thS, w, intFull, prices, totexp, u, aCtl, ng, n1, sv);
            allSame = allSame and _d1Same(f1, f3) and e1 == e3 and _d1Same(r1, r3);
        endif;
        s = s+1;
    endo;
    call check(allSame, tag $+ "1c criterion core and residuals identical at 4 starts");

    /* 2. Jacobian and one LM run (start 2) */
    thS = _directObjPack(starts[ng+1:2*ng, .], n1)./sv;
    call check(_quaidsStabJacobian(thS, 1e-6, w, intFull, prices, totexp, u, aCtl, ng, n1, n1, sv)
        == _directResidJacobianFDHomotopy(thS, 1e-6, w, intFull, prices, totexp, u, aCtl, ng, n1, sv, 1),
        tag $+ "2a finite-difference Jacobian identical");
    { a1, a2, a3, a4, a5, a6, a7 } = _quaidsStabLM(thS, w, intFull, prices, totexp, u, aCtl, ng, n1, n1, sv, 500, 1e-3, 1e-6);
    { b1, b2, b3, b4, b5, b6, b7 } = _directLMHomotopyDiag(thS, w, intFull, prices, totexp, u, aCtl, ng, n1, sv, 500, 1e-3, 1e-6, 0, 1, 0, 0, 0);
    call check(_d1Same(a1, b1) and _d1Same(a2, b2) and a3 == b3 and a4 == b4 and a5 == b5 and a6 == b6 and _d1Same(a7, b7),
        tag $+ "2b LM run from start 2 identical (theta, f, retcode, gnorm, iterations, rejections, diagnostics)");

    /* 3. starts */
    myStarts = _quaidsStabAllStarts(bStone, nIntFull, n1, q);
    call check(_d1Same(myStarts, starts), tag $+ "3a 16 starts identical to _d1AllStarts");
    if q == 0;
        call check(_d1Same(myStarts, _quaidsDirectAllStarts(bStone, nIntFull, n1)),
            tag $+ "3b AIDS starts identical to the prototype's _quaidsDirectAllStarts");
    endif;

    /* 4. critExact and shares */
    { c1, sh1 } = _quaidsStabCrit(qOut.homogB, w, intFull, prices, totexp, u, aCtl, ng, n1, n1, sv);
    { c2, sh2 } = _d1Crit(qOut.homogB, w, intFull, prices, totexp, u, aCtl, ng, n1, sv);
    call check(_d1Same(c1, c2) and _d1Same(sh1, sh2), tag $+ "4 critExact and fitted shares identical to _d1Crit");

    /* 5/6. probe */
    { pc, pe } = _quaidsStabProbe(w, intFull, prices, totexp, u, aCtl, ng, n1, n1, sv, myStarts);
    if q == 0;
        dOut = _quaidsDirectFit(w, intcpt, prices, totexp, instr, aCtl);
        call check(dOut.ok == 1 and _d1Same(pc, dOut.homogCrit) and pe == dOut.nEligible,
            tag $+ "5 AIDS probe criterion and eligible count identical to _quaidsDirectFit");
    else;
        bestL = 0;
        crL = miss(0, 0);
        nEl = 0;
        s = 1;
        do while s <= 16;
            theta0 = _directObjPack(starts[(s-1)*ng+1:s*ng, .], n1)./sv;
            { thEnd, fEnd, rc, gn, it, rej, diagv } = _directLMHomotopyDiag(theta0, w, intFull,
                prices, totexp, u, aCtl, ng, n1, sv, 500, 1e-3, 1e-6, 0, 1, 0, 0, 0);
            bEnd = _directObjUnpack(thEnd.*sv, ng, n1);
            { cE, shE } = _d1Crit(bEnd, w, intFull, prices, totexp, u, aCtl, ng, n1, sv);
            el = (rc == 0) and _d1Finite(cE) and _d1Finite(bEnd);
            if el;
                nEl = nEl+1;
                if bestL == 0;
                    bestL = s;
                    crL = cE;
                elseif cE > crL;
                    bestL = s;
                    crL = cE;
                endif;
            endif;
            s = s+1;
        endo;
        call check(_d1Same(pc, crL) and pe == nEl,
            tag $+ "6 QUAIDS L16 probe criterion and eligible count identical to D1's frozen-proc loop");
    endif;

    /* 7. tail ratio */
    { tailUp, tailRho, allUp } = _d1History(qOut.iterHistory);
    call check(_d1Same(_quaidsStabTailRatio(qOut.iterHistory), tailRho), tag $+ "7 tailRatio identical to _d1History");
    k = k+1;
endo;

print "";
if nfail == 0;
    print "ALL " $+ ftocv(ncheck, 1, 0) $+ " CHECKS PASSED";
else;
    print "" $+ ftocv(nfail, 1, 0) $+ " CHECKS FAILED";
endif;
