/*
** quaidsdirectmvp_test.e
**
** Tests for the PRIVATE symmetric point-estimate MVP wrapper
** quaidsdirectmvp.src (_quaidsSymMvpFit). Read-only against the frozen
** SYMMETRY_PROTOCOL.md v1 evidence under symmetry/ (covered by
** symmetry/SYM_FREEZE_MANIFEST.json); nothing is written there.
**
**   1. Bit-for-bit reproduction of stored stage C results (block conf)
**      on seeds 2001 and 2170 (determinism seeds), 2019 (near tie in
**      both arms) and 2051 (S selects start 6 of two basins): every S
**      and H cell of cells.csv (13 startTable columns), every stored
**      start endpoint of raw.csv, and the selected-arm fields of
**      seeds.csv (ok, selStart, nEligible, crit, asym, addUpErr,
**      homogErr, exactTies, margin, nearTie, iterations). Tolerance:
**      exact (%.17g round-trips every double).
**   2. The same on the Blanciforti86 real-data run (block real, G6).
**   3. Output contract: S bitwise symmetric, adding-up and homogeneity
**      within 1e-12, bRaw is the selected startRaw block, bFull is its
**      recovery, the caller's rndseed stream and control are untouched.
** The refusal cases are guard_error_cases/directlm_mvp_*.e (runner).
**
** Run with the repository's tests/ directory as the working directory:
**   tgauss -b -x ../dev/prototypes/aids_direct_lm/quaidsdirectmvp_test.e
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../dev/prototypes/aids_direct_lm/quaidsdirect.src;
#include ../dev/prototypes/aids_direct_lm/quaidsdirectsym.src;
#include ../dev/prototypes/aids_direct_lm/quaidsdirectmvp.src;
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

/* exact, missing-aware equality of two matrices */
proc (1) = sameMat(a, b);
    if rows(a) /= rows(b) or cols(a) /= cols(b);
        retp(0);
    endif;
    retp(missrv(a, -1e300) == missrv(b, -1e300));
endp;

/* Frozen artifacts of one run directory: numeric matrix + arm labels. */
proc (6) = loadRun(dir);
    local fc, fr, fs, cells, cellsArm, raw, rawArm, seedsM, seedsArm;
    fc = dir $+ "/cells.csv";
    fr = dir $+ "/raw.csv";
    fs = dir $+ "/seeds.csv";
    cells = csvReadM(fc, 2);
    cellsArm = csvReadSA(fc, 2, 3|3);
    raw = csvReadM(fr, 2);
    rawArm = csvReadSA(fr, 2, 3|3);
    seedsM = csvReadM(fs, 2);
    seedsArm = csvReadSA(fs, 2, 3|3);
    retp(cells, cellsArm, raw, rawArm, seedsM, seedsArm);
endp;

/*
** Compare one arm ("S" or "H") of a wrapper result with the stored rows of
** one seed. tbl/raws: the arm's startTable/startRaw; sel: the arm's
** selected-row fields ok|selStart|nEligible|crit|asym|addUpErr|homogErr|
** exactTies|margin|nearTie|iterations. Returns (cellsOk, rawOk, seedsOk).
*/
proc (3) = compareArm(seed, arm, tbl, raws, sel, cells, cellsArm, raw, rawArm, seedsM, seedsArm);
    local m, cOk, rOk, sOk;

    m = selif(cells, cells[., 2] .== seed .and (cellsArm .$== arm));
    cOk = 0;
    if rows(m) == rows(tbl);
        cOk = sameMat(m[., 4:16], tbl) and sameMat(m[., 4], seqa(1, 1, rows(tbl)));
    endif;

    /* raw.csv rows are in (start, row, col) order: vec(startRaw') */
    m = selif(raw, raw[., 2] .== seed .and (rawArm .$== arm));
    rOk = 0;
    if rows(m) == rows(raws)*cols(raws);
        rOk = sameMat(m[., 7], vec(raws'));
    endif;

    m = selif(seedsM, seedsM[., 2] .== seed .and (seedsArm .$== arm));
    sOk = 0;
    if rows(m) == 1;
        sOk = sameMat(m[1, 4 5 6 7 11 12 13 14 15 16 17]', sel);
    endif;
    retp(cOk, rOk, sOk);
endp;

proc (1) = selOfS(struct _quaidsSymMvpOut mOut);
    retp(mOut.ok|mOut.selStart|mOut.nEligible|mOut.crit|mOut.asym
        |mOut.addUpErr|mOut.homogErr|mOut.exactTies|mOut.marginOtherBasin
        |mOut.nearTie|mOut.iterations);
endp;

proc (1) = selOfH(struct _quaidsSymMvpOut mOut);
    local asym, addUp, homog;
    { asym, addUp, homog } = _quaidsSymMvpStructErrs(mOut.hBRaw, mOut.nIntFull);
    retp(mOut.hOk|mOut.hSelStart|mOut.hNEligible|mOut.hCrit|asym|addUp
        |homog|mOut.hExactTies|mOut.hMarginOtherBasin|mOut.hNearTie
        |mOut.hIterations);
endp;

/* Output-contract checks shared by every reproduced fit. */
proc (0) = checkContract(struct _quaidsSymMvpOut mOut, tag);
    local ng, sel, gm;
    ng = mOut.ng;
    sel = mOut.selStart;
    gm = mOut.bRaw[mOut.nIntFull+1:mOut.nIntFull+mOut.n1, .];
    call check(mOut.ok == 1 and mOut.status == 0 and mOut.experimental == 1
        and mOut.nStarts == 16,
        tag $+ ": ok = 1, status = 0, experimental = 1, 16 starts");
    call check(sameMat(gm, gm') and mOut.asym == 0,
        tag $+ ": S gamma block is bitwise symmetric");
    call check(mOut.addUpErr <= 1e-12 and mOut.homogErr <= 1e-12,
        tag $+ ": S adding-up and homogeneity within 1e-12");
    call check(sameMat(mOut.bRaw, mOut.startRaw[(sel-1)*ng+1:sel*ng, .])
        and sameMat(mOut.bFull, _quaidsDirectFull(mOut.bRaw, mOut.nIntFull))
        and sameMat(mOut.hBFull, _quaidsDirectFull(mOut.hBRaw, mOut.nIntFull)),
        tag $+ ": bRaw is the selected endpoint; bFull and hBFull are their recoveries");
endp;

struct quaidsControl aCtl;
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.homogenous = 1;

/* ===== 1. stage C (block conf), read only ===== */
print "--- 1. stored stage C seeds ---";
{ cells, cellsArm, raw, rawArm, seedsM, seedsArm } = loadRun("../dev/prototypes/aids_direct_lm/symmetry/conf");
seedList = 2001|2019|2051|2170;
i = 1;
do while i <= rows(seedList);
    seed = seedList[i];
    tag = "1/" $+ ftocv(seed, 1, 0);
    { w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(3000, seed, 0, 1);
    mOut = _quaidsSymMvpFit(w, intcpt, prices, totexp, instr, aCtl);
    { cOk, rOk, sOk } = compareArm(seed, "S", mOut.startTable, mOut.startRaw, selOfS(mOut),
        cells, cellsArm, raw, rawArm, seedsM, seedsArm);
    call check(cOk, tag $+ " S: 16 cells.csv rows reproduced exactly");
    call check(rOk, tag $+ " S: every raw.csv endpoint reproduced exactly");
    call check(sOk, tag $+ " S: seeds.csv selection and structure fields reproduced exactly");
    { cOk, rOk, sOk } = compareArm(seed, "H", mOut.hStartTable, mOut.hStartRaw, selOfH(mOut),
        cells, cellsArm, raw, rawArm, seedsM, seedsArm);
    call check(cOk, tag $+ " H: 16 cells.csv rows reproduced exactly");
    call check(rOk, tag $+ " H: every raw.csv endpoint reproduced exactly");
    call check(sOk, tag $+ " H: seeds.csv selection and structure fields reproduced exactly");
    checkContract(mOut, tag);
    i = i + 1;
endo;
/* negative controls (mOut is seed 2170): the comparison can fail */
badRaw = mOut.startRaw;
badRaw[3, 2] = badRaw[3, 2] + 1e-15*maxc(abs(vec(badRaw)));
badTbl = mOut.startTable;
badTbl[16, 4] = badTbl[16, 4] + 1e-12;
{ cOk, rOk, sOk } = compareArm(2170, "S", badTbl, badRaw, selOfS(mOut) + (seqa(1, 1, 11) .== 4)*1e-12,
    cells, cellsArm, raw, rawArm, seedsM, seedsArm);
call check(not cOk and not rOk and not sOk,
    "1: negative control: perturbed cells, endpoints and criterion are each detected");
{ cOk, rOk, sOk } = compareArm(2170, "S", mOut.hStartTable, mOut.hStartRaw, selOfH(mOut),
    cells, cellsArm, raw, rawArm, seedsM, seedsArm);
call check(not cOk and not rOk and not sOk,
    "1: negative control: H results do not match the stored S rows");

/* the chosen seeds exercise the selection diagnostics */
m2051 = selif(seedsM, seedsM[., 2] .== 2051 .and (seedsArm .$== "S"));
m2019 = selif(seedsM, seedsM[., 2] .== 2019 .and (seedsArm .$== "S"));
call check(m2019[1, 16] == 1 and m2051[1, 5] == 6 and not scalmiss(m2051[1, 15]),
    "1: stored seeds include an S near tie (2019) and an S two-basin selection (2051)");
clear cells, cellsArm, raw, rawArm, seedsM, seedsArm;

/* ===== 2. real data (Blanciforti86, block real), read only ===== */
print "--- 2. stored real-data run ---";
{ cells, cellsArm, raw, rawArm, seedsM, seedsArm } = loadRun("../dev/prototypes/aids_direct_lm/symmetry/real");
data = loadd("fixtures/published/blanciforti86_food32.csv");
w = data[., "wFood1" "wFood2" "wFood3" "wFood4"];
prices = ln(data[., "pFood1" "pFood2" "pFood3" "pFood4"]);
totexp = ln(data[., "xFood"]);
instr = ln(data[., "xAgg"]);
struct quaidsControl ctlIn;
ctlIn = aCtl;
rndseed 424242;
r1 = rndn(5, 1);
rndseed 424242;
mReal = _quaidsSymMvpFit(w, 0, prices, totexp, instr, ctlIn);
r2 = rndn(5, 1);
{ cOk, rOk, sOk } = compareArm(0, "S", mReal.startTable, mReal.startRaw, selOfS(mReal),
    cells, cellsArm, raw, rawArm, seedsM, seedsArm);
call check(cOk and rOk and sOk, "2 S: real-data cells, endpoints and selection reproduced exactly");
{ cOk, rOk, sOk } = compareArm(0, "H", mReal.hStartTable, mReal.hStartRaw, selOfH(mReal),
    cells, cellsArm, raw, rawArm, seedsM, seedsArm);
call check(cOk and rOk and sOk, "2 H: real-data cells, endpoints and selection reproduced exactly");
checkContract(mReal, "2 real");
call check(mReal.n == 4 and mReal.ng == 6 and mReal.nIntFull == 1 and mReal.nobs == 32,
    "2: real-data dimensions (n = 4, ng = 6, nIntFull = 1, T = 32)");

/* ===== 3. caller state ===== */
print "--- 3. caller state ---";
call check(r1 == r2, "3a: the caller's rndseed/rndn stream is unaffected by a fit");
call check(ctlIn.linear == 1 and ctlIn.homogenous == 1 and ctlIn.b0 == 0
    and ctlIn.maxiter == aCtl.maxiter,
    "3b: the caller's control struct is not modified");
call check(strlen(mReal.scope) > 0 and strindx(mReal.scope, "Point estimates only", 1) > 0,
    "3c: the evidence limitations are returned in scope");

print;
if nfail == 0;
    print "ALL " $+ ftocv(ncheck, 1, 0) $+ " CHECKS PASSED";
else;
    print "" $+ ftocv(nfail, 1, 0) $+ " CHECKS FAILED";
endif;
