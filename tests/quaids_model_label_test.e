/*
** quaids_model_label_test.e
**
** Owner decision O16 (2026-12-31): the model label and support tier follow
** BOTH aCtl.linear and aCtl.maxiter.
**   linear = 1, maxiter = 1   -> "LA-AIDS"       (tier Stable)
**   linear = 0, maxiter = 1   -> "Stone QUAIDS"  (tier Experimental): the
**                                one-step Stone-index fit WITH the
**                                quadratic term, labelled "LA-AIDS" before
**   linear = 1, maxiter > 1   -> "AIDS"          (unchanged, Experimental)
**   linear = 0, maxiter > 1   -> "QUAIDS"        (unchanged, Experimental)
** Checked in quaidsFit() (qOut.model), in the scenario engine's private
** _qsModelName()/_qsTier(), through quaidsScenarioWorkflowFit() (which
** calls the household welfare and the shared incidence core directly), and
** through the public quaidsWelfareIncidence() wrapper on the workflow's
** household welfare. Also checks that a Stone QUAIDS fit really carries
** the lambda row (one more coefficient row than LA-AIDS on the same data),
** that both one-step fits report iterations = 0 and converged = 1 (the
** values quaidsFit() sets when maxiter == 1), that the stability
** diagnostic still treats Stone QUAIDS as NOT-ITERATED, and that
** printQuaids() prints the Stone QUAIDS heading for linear = 0 and the
** unchanged LA-AIDS heading for linear = 1.
**
** Run from the tests/ directory:
**   tgauss -b -x quaids_model_label_test.e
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
#include quaidsfixtures.src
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

struct quaidsControl aLA;
struct quaidsControl aSQ;
struct quaidsControl aIA;
struct quaidsControl aIQ;
struct quaidsControl aSQs;
struct quaidsControl aLAs;
struct quaidsHHWelfareOut hwSQ;
struct quaidsIncidenceOut incSQ;
struct quaidsSurveyDesign des;
struct quaidsScenario sc;

print "--- quaidsFit labels ---";
{ w, intcpt, prices, totexp, instr, trueParams } = _quaidsSyntheticDGP(1000, 11, 1, 1);

aLA = quaidsControlCreate();
aLA.linear = 1;
aLA.maxiter = 1;
aSQ = aLA;
aSQ.linear = 0;
aIA = aLA;
aIA.maxiter = 100;
aIQ = aSQ;
aIQ.maxiter = 100;

qLA = quaidsFit(w, intcpt, prices, totexp, instr, aLA);
qSQ = quaidsFit(w, intcpt, prices, totexp, instr, aSQ);
qIA = quaidsFit(w, intcpt, prices, totexp, instr, aIA);
qIQ = quaidsFit(w, intcpt, prices, totexp, instr, aIQ);

call check(qLA.model $== "LA-AIDS" and qLA.linear == 1 and qLA.maxiter == 1, "linear = 1, maxiter = 1: model LA-AIDS");
call check(qSQ.model $== "Stone QUAIDS" and qSQ.linear == 0 and qSQ.maxiter == 1, "linear = 0, maxiter = 1: model Stone QUAIDS");
call check(qIA.model $== "AIDS", "linear = 1, maxiter = 100: model AIDS (unchanged)");
call check(qIQ.model $== "QUAIDS", "linear = 0, maxiter = 100: model QUAIDS (unchanged)");
call check(rows(qSQ.bestB) == rows(qLA.bestB) + 1, "Stone QUAIDS carries the lambda row (one more bestB row than LA-AIDS)");
call check(qLA.converged == 1 and qSQ.converged == 1 and qLA.iterations == 0 and qSQ.iterations == 0, "both one-step fits report converged = 1 and iterations = 0 (the maxiter == 1 values set by quaidsFit)");

/* printQuaids one-step headings (O16): capture the printout, then search it */
output file = .model_label_print.txt reset;
screen off;
call printQuaids(qSQ);
screen on;
output off;
pSQ = strreplace(getf(".model_label_print.txt", 0), chrs(13), "");
output file = .model_label_print.txt reset;
screen off;
call printQuaids(qLA);
screen on;
output off;
pLA = strreplace(getf(".model_label_print.txt", 0), chrs(13), "");
call deleteFile(".model_label_print.txt");
call check(strindx(pSQ, "STONE QUAIDS (ONE STEP, STONE PRICE INDEX, QUADRATIC TERM)", 1) > 0
    and strindx(pSQ, "LINEARIZED AIDS WITH STONE PRICE INDEX", 1) == 0,
    "printQuaids, linear = 0, maxiter = 1: Stone QUAIDS heading, not the LA-AIDS heading");
call check(strindx(pLA, "LINEARIZED AIDS WITH STONE PRICE INDEX", 1) > 0 and strindx(pLA, "STONE QUAIDS", 1) == 0,
    "printQuaids, linear = 1, maxiter = 1: LA-AIDS heading unchanged");

dSQ = quaidsStabilityDiagnostics(qSQ);
call check(dSQ.status == 7 and dSQ.statusLabel $== "NOT-ITERATED", "Stone QUAIDS: quaidsStabilityDiagnostics still NOT-ITERATED");

print "--- scenario engine labels and tiers ---";
call check(_qsModelName(aLA) $== "LA-AIDS" and _qsTier(_qsModelName(aLA)) $== "Stable", "_qsModelName/_qsTier: LA-AIDS, Stable");
call check(_qsModelName(aSQ) $== "Stone QUAIDS" and _qsTier(_qsModelName(aSQ)) $== "Experimental", "_qsModelName/_qsTier: Stone QUAIDS, Experimental");
call check(_qsModelName(aIA) $== "AIDS" and _qsTier(_qsModelName(aIA)) $== "Experimental", "_qsModelName/_qsTier: AIDS, Experimental (unchanged)");
call check(_qsModelName(aIQ) $== "QUAIDS" and _qsTier(_qsModelName(aIQ)) $== "Experimental", "_qsModelName/_qsTier: QUAIDS, Experimental (unchanged)");
call check(_qsTier(qSQ.model) $== "Experimental" and _qsTier(qLA.model) $== "Stable", "_qsTier of quaidsFit labels: Stone QUAIDS Experimental, LA-AIDS Stable");

hh = _qsfHouseholds();
s = hh[., 6];
des = _qsfDesign(hh);
grp = quaidsWeightedQuantileGroups(hh[., 13], s, 5);
sc = _qsfScenario(1, hh);

{ wq, ziq, prq, txq, instrq, bTq } = quaidsScenarioFixture(2, .01, 32);
aSQs = aSQ;
aSQs.alpha0 = 0;
scSQ = quaidsScenarioWorkflowFit(wq, ziq, prq, txq, instrq, aSQs, sc, des, grp);
call check(scSQ.model $== "Stone QUAIDS" and scSQ.tier $== "Experimental", "quaidsScenarioWorkflowFit: Stone QUAIDS, tier Experimental");
call check(scSQ.inc.model $== "Stone QUAIDS" and scSQ.inc.tier $== "Experimental", "workflow incidence: Stone QUAIDS, tier Experimental");
hwSQ = scSQ.hw;
call check(hwSQ.model $== "Stone QUAIDS", "workflow household welfare: model Stone QUAIDS");
incSQ = quaidsWelfareIncidence(hwSQ, des, grp);
call check(incSQ.model $== "Stone QUAIDS" and incSQ.tier $== "Experimental", "public quaidsWelfareIncidence on that welfare: Stone QUAIDS, tier Experimental");

aLAs = aLA;
aLAs.alpha0 = 0;
scLA = quaidsScenarioWorkflowFit(wq, ziq, prq, txq, instrq, aLAs, sc, des, grp);
call check(scLA.model $== "LA-AIDS" and scLA.tier $== "Stable", "quaidsScenarioWorkflowFit: LA-AIDS, tier Stable (unchanged)");

print "";
if nfail == 0;
    print "ALL " $+ ftocv(ncheck, 1, 0) $+ " CHECKS PASSED";
else;
    print "" $+ ftocv(nfail, 1, 0) $+ " CHECKS FAILED";
endif;
