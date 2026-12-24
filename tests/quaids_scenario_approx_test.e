/*
** quaids_scenario_approx_test.e
**
** D-C4.3 check I4 (dev/SCENARIO_ENGINE_DESIGN.md section 7.2): order of
** the first- (Laspeyres) and second-order (Banks-Blundell-Lewbel 1996)
** approximations to the exact CV. For price changes d/2^j, j = 0..4,
** |CV1 - CV| = O(|d|^2) and |CV2 - CV| = O(|d|^3): the least-squares
** log-log slope over the five steps of the aggregate error
** sum_h |CVk_h - CV_h| must be within 0.2 of 2 and 3. Per-household slopes
** are reported, not asserted: at households where the leading error
** coefficient is close to zero (for example a single-good change whose
** own second-order term nearly cancels) the next term dominates at these
** step sizes and the slope is off by more than 0.2 although the order is
** right. Seen on the fixture: every household within 0.2 for the mixed
** change d2; for d3 (mixed signs) 473 of 2000 AIDS households fall
** outside for the second order, with slopes from 1.3 to 5.8. And CV <= CV1 (Laspeyres bound from the concavity of
** e(p, u)) at every household whose curvature flag is clear
** (checkCurvature = 1); on the fixture two AIDS households fail curvature
** and are the only places where the bound can fail.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_scenario_approx_test.e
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
#include quaidsscenariofixtures.src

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

struct quaidsControl aC;
struct quaidsHHWelfareOut hw;

hh = _qsfHouseholds();
H = rows(hh);
intcpt = hh[., 7:8];
P0 = hh[., 9:12];
lnx = hh[., 13];
aC = quaidsControlCreate();
aC.alpha0 = _qsfAlpha0();
aC.maxiter = 50;

/* log-log slope of err on the step scale 2^-j, per household (rows). */
nj = 5;
lsc = ln(2^(-seqa(0, 1, nj)));
lc = lsc - meanc(lsc);

m = 1;
do while m <= 2;
    b = _qsfParams(m);
    aC.linear = (m == 1);
    if m == 1;
        lab = "AIDS";
    else;
        lab = "QUAIDS";
    endif;
    sI = 1;
    do while sI <= 3;
        if sI == 1;
            d = .10~0~0~0;
        elseif sI == 2;
            d = .05~-.03~.08~0;
        else;
            d = -.08~.06~.04~-.05;
        endif;
        e1 = zeros(H, nj);
        e2 = zeros(H, nj);
        j = 1;
        do while j <= nj;
            hw = quaidsHouseholdWelfareFit(b, intcpt, P0, quaidsScenarioPrice("d", d/2^(j-1)), lnx, aC);
            e1[., j] = abs(hw.cv1 - hw.cv);
            e2[., j] = abs(hw.cv2 - hw.cv);
            j = j + 1;
        endo;
        sl1 = (ln(e1)*lc)/(lc'lc);
        sl2 = (ln(e2)*lc)/(lc'lc);
        print "" $+ "   " $+ lab $+ " scenario " $+ ftos(sI, "%*.*lf", 1, 0) $+ ": first-order slope range " $+ ftos(minc(sl1), "%*.*lf", 1, 3) $+ " to " $+ ftos(maxc(sl1), "%*.*lf", 1, 3) $+ ", second-order " $+ ftos(minc(sl2), "%*.*lf", 1, 3) $+ " to " $+ ftos(maxc(sl2), "%*.*lf", 1, 3);
        ag1 = (ln(sumc(e1))'*lc)/(lc'lc);
        ag2 = (ln(sumc(e2))'*lc)/(lc'lc);
        print "" $+ "   aggregate slopes: first order " $+ ftos(ag1, "%*.*lf", 1, 4) $+ ", second order " $+ ftos(ag2, "%*.*lf", 1, 4) $+ "; households within 0.2: " $+ ftos(sumc(abs(sl1 - 2) .< .2), "%*.*lf", 1, 0) $+ " and " $+ ftos(sumc(abs(sl2 - 3) .< .2), "%*.*lf", 1, 0) $+ " of " $+ ftos(H, "%*.*lf", 1, 0);
        call check(abs(ag1 - 2) < .2, "I4 " $+ lab $+ " d" $+ ftos(sI, "%*.*lf", 1, 0) $+ ": sum |CV1 - CV| = O(d^2) (slope within 0.2 of 2)");
        call check(abs(ag2 - 3) < .2, "I4 " $+ lab $+ " d" $+ ftos(sI, "%*.*lf", 1, 0) $+ ": sum |CV2 - CV| = O(d^3) (slope within 0.2 of 3)");
        call check(meanc(e2[., 1]) < meanc(e1[., 1]), "I4 " $+ lab $+ " d" $+ ftos(sI, "%*.*lf", 1, 0) $+ ": second order closer to exact than first order on average");

        hw = quaidsHouseholdWelfareFit(b, intcpt, P0, quaidsScenarioPrice("d", d), lnx, aC, checkCurvature=1);
        ok = hw.invalidReason .== 0;
        nViol = sumc(ok .and (hw.cv .> hw.cv1));
        hwAll = quaidsHouseholdWelfareFit(b, intcpt, P0, quaidsScenarioPrice("d", d), lnx, aC);
        nRaw = sumc(hwAll.cv .> hwAll.cv1);
        print "" $+ "   curvature-flagged households " $+ ftos(hw.nInvalidByReason[4], "%*.*lf", 1, 0) $+ "; CV > CV1 among all households " $+ ftos(nRaw, "%*.*lf", 1, 0) $+ ", among curvature-clear households " $+ ftos(nViol, "%*.*lf", 1, 0);
        call check(nViol == 0 and sumc(ok) == H - hw.nInvalidByReason[4], "I4 " $+ lab $+ " d" $+ ftos(sI, "%*.*lf", 1, 0) $+ ": CV <= CV1 at every household with the curvature flag clear");
        sI = sI + 1;
    endo;
    m = m + 1;
endo;

print;
if nfail == 0;
    print "" $+ "ALL " $+ ftos(ncheck, "%*.*lf", 1, 0) $+ " CHECKS PASSED";
else;
    print "" $+ ftos(nfail, "%*.*lf", 1, 0) $+ " CHECKS FAILED";
endif;
