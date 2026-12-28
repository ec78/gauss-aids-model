/*
** quaids_formula_instr_test.e
**
** quaidsFull() instrVars selectors. D-C2.3 (PR #22) made scalar
** instrVars = 0 mean "no instruments", but tested instrVars == 0 in the
** same "and" as type(instrVars) == 6. GAUSS evaluates both operands, so a
** single string name longer than 8 characters (examples/02's
** "WageIncome") raised error G0071 (type mismatch). Short names worked,
** which is why quaids_exogenous_test.e's "z" never caught it.
**
** Each quaidsFull() call is compared exactly with the quaidsFit() call
** on the same matrices: one long string name, one short name, one numeric
** column index, a two-name list, scalar 0 and a long name in exogenous
** mode. Scalar 0 in IV mode must still stop with quaidsFit()'s error:
** guard_error_cases/formula_instr_zero_iv_mode.e.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_formula_instr_test.e
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidsformula.src;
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

proc maxAbs(a, b);
    retp(maxc(maxc(abs(a - b))));
endp;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(600, 11, 0, 1);
seed2 = 23;
instr2 = instr + 2*rndns(rows(instr), 1, seed2);

dat = w~prices~totexp~instr~instr2~intcpt;
nm = "ShareFood" $| "ShareHousing" $| "ShareTransport" $| "ShareLeisure" $| "ShareOther"
    $| "PriceFood" $| "PriceHousing" $| "PriceTransport" $| "PriceLeisure" $| "PriceOther"
    $| "LogTotalExpenditure" $| "WageIncome" $| "z2" $| "HouseholdSize";
df_ = asDF(dat, nm);
sv = "ShareFood" $| "ShareHousing" $| "ShareTransport" $| "ShareLeisure" $| "ShareOther";
pv = "PriceFood" $| "PriceHousing" $| "PriceTransport" $| "PriceLeisure" $| "PriceOther";
call check(cols(w) == 5 and cols(dat) == 14, "fixture: 5 goods, 14 dataframe columns");

aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;

/* ---------------- IV mode (default) ---------------- */
qM = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
qL = quaidsFull(df_, sv, pv, "LogTotalExpenditure", "WageIncome", "HouseholdSize", aCtl);
call check(maxAbs(qL.bestB, qM.bestB) == 0 and qL.ninst == 1,
    "IV: one string name longer than 8 characters equals quaidsFit (was a G0071 type mismatch)");
qN = quaidsFull(df_, sv, pv, "LogTotalExpenditure", 12, "HouseholdSize", aCtl);
call check(maxAbs(qN.bestB, qM.bestB) == 0 and qN.ninst == 1,
    "IV: numeric column index 12 equals quaidsFit");

qM2 = quaidsFit(w, intcpt, prices, totexp, instr2, aCtl);
qS = quaidsFull(df_, sv, pv, "LogTotalExpenditure", "z2", "HouseholdSize", aCtl);
call check(maxAbs(qS.bestB, qM2.bestB) == 0 and qS.ninst == 1,
    "IV: one short string name equals quaidsFit");

qMm = quaidsFit(w, intcpt, prices, totexp, instr~instr2, aCtl);
qLm = quaidsFull(df_, sv, pv, "LogTotalExpenditure", "WageIncome" $| "z2", "HouseholdSize", aCtl);
call check(maxAbs(qLm.bestB, qMm.bestB) == 0 and qLm.ninst == 2,
    "IV: two-name instrument list equals quaidsFit with both columns");
qNm = quaidsFull(df_, sv, pv, "LogTotalExpenditure", 12|13, "HouseholdSize", aCtl);
call check(maxAbs(qNm.bestB, qMm.bestB) == 0 and qNm.ninst == 2,
    "IV: two numeric column indices equal quaidsFit with both columns");

/* ---------------- exogenous mode ---------------- */
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
qE0 = quaidsFit(w, intcpt, prices, totexp, 0, aCtl);
qF0 = quaidsFull(df_, sv, pv, "LogTotalExpenditure", 0, "HouseholdSize", aCtl);
call check(maxAbs(qF0.bestB, qE0.bestB) == 0 and qF0.ninst == 0,
    "exogenous: scalar 0 means no instruments, equals quaidsFit with instr = 0");
qE1 = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
qF1 = quaidsFull(df_, sv, pv, "LogTotalExpenditure", "WageIncome", "HouseholdSize", aCtl);
call check(maxAbs(qF1.bestB, qE1.bestB) == 0 and qF1.ninst == 1
    and qF1.endogTestValid == 1 and qF1.endogTestStat == qE1.endogTestStat,
    "exogenous: one long string name keeps the instrument, same fit and endogeneity test as quaidsFit");

print "";
if nfail == 0;
    print "ALL " $+ ftocv(ncheck, 1, 0) $+ " CHECKS PASSED";
else;
    print "" $+ ftocv(nfail, 1, 0) $+ " CHECKS FAILED";
endif;
