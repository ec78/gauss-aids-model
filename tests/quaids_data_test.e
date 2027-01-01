/*
** quaids_data_test.e
**
** Stage C (fresh-user audit U12, U3): src/quaidsdata.src.
**   quaidsFullData  returns exactly the matrices quaidsFull() selects, and
**                   the column names
**   quaidsFullFit   estimates == quaidsFull() (unweighted) and ==
**                   quaidsFit() on the matrices (weighted); the names are
**                   the column names; the exogenous no-instrument path and
**                   numeric instrument indices keep the default names
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_data_test.e
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidsformula.src
#include ../src/quaidsrobust.src
#include ../src/quaidspost.src
#include ../src/quaidsdata.src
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

proc (1) = maxAbs(a, b);
    retp(maxc(maxc(abs(a - b))));
endp;

{ w, intcpt, prices, totexp, instr, trueParams } = _quaidsSyntheticDGP(1000, 204, 0, 1);

sv = "wFood" $| "wHousing" $| "wTransport" $| "wCloth" $| "wOther";
pv = "pFood" $| "pHousing" $| "pTransport" $| "pCloth" $| "pOther";
data = asDF(w[., 1], sv[1]);
i = 2;
do while i <= 5;
    data = dfaddcol(data, sv[i], w[., i]);
    i = i + 1;
endo;
i = 1;
do while i <= 5;
    data = dfaddcol(data, pv[i], prices[., i]);
    i = i + 1;
endo;
data = dfaddcol(data, "lnx", totexp);
data = dfaddcol(data, "lninc", instr);
data = dfaddcol(data, "age", intcpt);

aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
aCtl = quaidsSetHomogeneity(aCtl, 1);

fd = quaidsFullData(data, sv, "age", pv, "lnx", "lninc");
call check(maxAbs(fd.w, w) == 0 and maxAbs(fd.prices, prices) == 0 and maxAbs(fd.totexp, totexp) == 0
    and maxAbs(fd.instr, instr) == 0 and maxAbs(fd.intcpt, intcpt) == 0, "fullData: matrices == the source matrices exactly");
call check(fd.goodNames[2] $== "wHousing" and fd.priceNames[3] $== "pTransport" and fd.shifterNames[1] $== "age"
    and fd.instrNames[1] $== "lninc" and fd.totexpName $== "lnx" and fd.nobs == 1000, "fullData: column names returned");

qFull = quaidsFull(data, sv, pv, "lnx", "lninc", "age", aCtl);
qFF = quaidsFullFit(data, sv, "age", pv, "lnx", "lninc", aCtl);
call check(maxAbs(qFF.bestB, qFull.bestB) == 0 and maxAbs(qFF.bestV, qFull.bestV) == 0 and qFF.symStat == qFull.symStat,
    "fullFit: estimates == quaidsFull() exactly");
call check(qFull.wnam[2] $== "W2", "fullFit: quaidsFull() still names goods W1..Wn (unchanged)");
call check(qFF.wnam[1] $== "wFood" and qFF.wnam[2] $== "wHousing" and qFF.wnam[3] $== "wTranspo",
    "fullFit: goods named from the share columns (cut to 8 characters)");
call check(qFF.xnam[2] $== "age" and qFF.znam[1] $== "lninc", "fullFit: shifter and instrument names");

wt = 0.5 + (seqa(1, 1, 1000) % 5)/5;
qFW = quaidsFullFit(data, sv, "age", pv, "lnx", "lninc", aCtl, wt);
qMW = quaidsFit(w, intcpt, prices, totexp, instr, aCtl, wt);
call check(qFW.weighted == 1 and maxAbs(qFW.bestB, qMW.bestB) == 0 and maxAbs(qFW.bestV, qMW.bestV) == 0,
    "fullFit: weighted fit == quaidsFit(..., weight) exactly");
call check(maxAbs(qFW.bestB, qFF.bestB) > 0, "fullFit: the weight changes the estimates");

qF0 = quaidsFullFit(data, sv, 0, pv, "lnx", "lninc", aCtl);
qM0 = quaidsFit(w, 0, prices, totexp, instr, aCtl);
call check(qF0.nint == 0 and maxAbs(qF0.bestB, qM0.bestB) == 0 and rows(qF0.xnam) == 1, "fullFit: no shifters (extraVars = 0)");

aCtlX = quaidsSetExpenditureMode(aCtl, "exogenous");
qFX = quaidsFullFit(data, sv, "age", pv, "lnx", 0, aCtlX);
qMX = quaidsFit(w, intcpt, prices, totexp, 0, aCtlX);
call check(qFX.ninst == 0 and maxAbs(qFX.bestB, qMX.bestB) == 0 and qFX.wnam[5] $== "wOther", "fullFit: exogenous mode without instruments");

ci = 12;
qFI = quaidsFullFit(data, sv, "age", pv, "lnx", ci, aCtl);
call check(maxAbs(qFI.bestB, qFF.bestB) == 0 and qFI.znam[1] $== qFull.znam[1], "fullFit: numeric instrument index keeps the default instrument name");

print;
print "-----------------------------------------------------------";
if nfail == 0;
    print ftos(ncheck, "DATAFRAME HELPERS TEST: ALL %*.*lf CHECKS PASSED", 1, 0);
else;
    print ftos(nfail, "DATAFRAME HELPERS TEST: %*.*lf CHECKS FAILED", 1, 0);
endif;
print "-----------------------------------------------------------";
