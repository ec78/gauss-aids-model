/*
** 12_applied_workflow.e
**
** quaidsWorkflowFit() bundles the individual pieces demonstrated across
** this suite (preflight, quaidsFit, predicted shares/elasticities at
** the sample mean, robust standard errors) into one silent, struct-
** returning call -- the fastest path from raw data to a usable applied
** result. quaidsWorkflowScenarioFit() adds an explicit CV/EV price-
** change scenario on top. See docs/USAGE_GUIDE.md's "Choosing An API"
** section.
**
** Run from the examples/ directory:
**   tgauss -b -x 12_applied_workflow.e
*/

new;
library quaids;
#include example_data.src

{ w, intcpt, prices, totexp, instr } = quaidsExampleData(3000, 204);
goodNames = quaidsExampleGoodNames();

aCtl = quaidsControlCreate();
aCtl.linear = 1;         // LA-AIDS (Stable tier): both switches are
aCtl.maxiter = 1;        // needed -- see 01_basic_estimation.e, section 2
aCtl = quaidsSetHomogeneity(aCtl, 1);

/* ---------------------------------------------------------------------
** One call: preflight summary, fit, mean-point shares/elasticities, and
** heteroskedasticity-robust standard errors.
** --------------------------------------------------------------------- */

wfOut = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl);

print "Model:" wfOut.model;
print "Converged:" wfOut.converged "in" wfOut.iterations "iterations";

/* The workflow echoes the cheap, struct-only stability tier. For this
   LA-AIDS fit it reports NOT-ITERATED: there is no iteration that could
   stop at a wrong fixed point. If you switch to iterated AIDS or QUAIDS,
   converged is not the same as correct and the cheap tier never
   establishes stability (stabilityEstablished is always 0); see
   01_basic_estimation.e, section 5, for the checks to run. */
print "Stability (cheap tier): " $+ wfOut.stabilityLabel;
if wfOut.stabilityStatus /= 7 and wfOut.stabilityEstablished == 0;
    print "STABILITY NOT ESTABLISHED: the results below are not routine output.";
endif;
print "";
print "Preflight (echoed inside the workflow struct):";
print "  ok:" wfOut.preflightOk "  warnings:" wfOut.preflightWarnings;
print "  (ok is 0 here: this synthetic dataset has negative budget shares by";
print "   design -- see 03_preflight_diagnostics.e. The workflow does not stop";
print "   on a failed preflight; with your own data, treat ok == 0 as a reason";
print "   to stop and call quaidsPreflight()/printQuaidsPreflight().)";
print "  weak instrument flag:" wfOut.preflightWeakIV;
print "";
print "Model/restriction summary:";
print "  symmetry rejected at 5%?" wfOut.symPval < .05;
print "  overidentification test valid (ninst > nu)?" wfOut.overidValid;
print "  (this example uses exactly one instrument, so it is exactly";
print "   identified -- the overidentification test needs a genuinely";
print "   extra instrument, and is not applicable here.)";
print "  quadratic-term test valid (needs an unconstrained QUAIDS fit)?" wfOut.quadraticValid;
print "  (not applicable here -- this workflow fit imposes homogeneity/";
print "   symmetry; see 04_hypothesis_tests.e for the unconstrained case.)";

print "";
print "Predicted shares at the sample mean:";
print goodNames';
print wfOut.shares';
print "Income elasticities at the sample mean:";
print wfOut.incomeElas';
print "";
print "Robust (heteroskedasticity-robust) coefficient SE mean:" meanc(vec(wfOut.robustSE));
print "Robust-propagated predicted-share SE:" wfOut.sharesRobustSE';

/* ---------------------------------------------------------------------
** Add an explicit CV/EV scenario: a 10% price increase on Housing,
** evaluated at the same sample-mean point the base workflow used.
** --------------------------------------------------------------------- */

pricesPt1 = wfOut.evalPrices;
pricesPt1[2] = pricesPt1[2] + ln(1.10);

wfScenario = quaidsWorkflowScenarioFit(w, intcpt, prices, totexp, instr, aCtl,
    wfOut.evalIntcpt, wfOut.evalPrices, pricesPt1, wfOut.evalTotexp);

print "";
print "=== 10% Housing price increase scenario ===";
if wfScenario.welfareValid;
    print "CV:" wfScenario.cv "  se:" wfScenario.seCV;
    print "EV:" wfScenario.ev "  se:" wfScenario.seEV;
endif;
if wfScenario.welfareRobustValid;
    print "Robust se -- CV:" wfScenario.seCVRobust "  EV:" wfScenario.seEVRobust;
endif;

print "";
print "Next: 13_pubtable_reporting.e -- exporting these results to";
print "LaTeX/Markdown/CSV tables.";
