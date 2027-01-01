/*
** 01_basic_estimation.e
**
** The starting point for the example suite: build a small synthetic
** household budget-share dataset, choose a model (starting from the
** Stable LA-AIDS), fit it, and read the printed report, then fit QUAIDS
** and run the checks an iterated model needs. See docs/USAGE_GUIDE.md's
** "Choosing An API" and "Choosing A Model" sections for the full
** picture; examples/README.md
** lists the rest of the suite (dataframe input, diagnostics, hypothesis
** tests, elasticities, welfare, zero-share correction, robust/replicate
** standard errors, curvature, survey weighting, workflows, reporting).
**
** Run from the examples/ directory:
**   tgauss -b -x 01_basic_estimation.e
*/

new;
library quaids;
#include example_data.src

/* ---------------------------------------------------------------------
** 1. The data
**
** quaidsExampleData() (examples/example_data.src) simulates a household
** budget survey: 5 spending categories (w, TxN budget shares that sum to
** 1 in every row), an intercept-shifter (intcpt, here a household-size
** variable), log prices for each category (prices), log total
** expenditure (totexp), and an instrument for total expenditure
** (instr, a log wage-income variable -- by default quaidsFit() treats total
** expenditure as endogenous and instruments it, so this argument is
** required; the opt-in exogenous mode is shown in
** 15_exogenous_and_endogeneity.e).
** --------------------------------------------------------------------- */

{ w, intcpt, prices, totexp, instr } = quaidsExampleData(3000, 204);
goodNames = quaidsExampleGoodNames();

print "Budget categories:" goodNames';
print "Observations:" rows(w);
print "Row sums of w (adding-up; should all equal 1):" minc(sumc(w')) maxc(sumc(w'));

/* A genuine caveat, not a bug: this synthetic DGP's INDIVIDUAL shares are
   not bounded to [0,1] the way real expenditure fractions are, even
   though they always sum to exactly 1 (checked above) -- see
   example_data.src's own header comment for why. Real survey shares
   don't look like this; this dataset is tuned for reliable estimator
   convergence across the whole example suite, not visual realism.
   Because of the negative cells, quaidsPreflight() FAILS on this
   dataset (pOut.ok = 0; see 03_preflight_diagnostics.e). The examples
   fit it anyway to show the estimator. With your own data, a failed
   preflight means fix the data first, not fit it. */
print "Mean w (can be outside [0,1] -- see the comment above):" meanc(w)';

/* ---------------------------------------------------------------------
** 2. The control structure: start from the Stable model
**
** quaidsControlCreate() returns a control struct. Two switches choose
** the model, and BOTH matter:
**
**   aCtl.linear   (the quadratic term)
**                 1 = without the quadratic log-expenditure term
**                 0 = with it (the QUAIDS family)
**   aCtl.maxiter  (the price index)
**                 1 = one step with the Stone price index, no iteration
**                 >1 = iterate the nonlinear translog price index
**
**   linear  maxiter   model (qOut.model)   support tier
**   ------  -------   ------------------   ------------------------------
**     1       1       "LA-AIDS"            Stable: nothing to converge
**     0       1       "Stone QUAIDS"       Experimental: NOT LA-AIDS
**     1      >1       "AIDS" (iterated)    Experimental: check convergence
**     0      >1       "QUAIDS"             Experimental, highest risk
**
** Setting only aCtl.maxiter = 1 is not enough: quaidsControlCreate()'s
** own defaults are linear = 0, maxiter = 50 (iterated QUAIDS), so
** maxiter = 1 alone gives the quadratic Stone-index model, labelled
** "Stone QUAIDS", not LA-AIDS. See README.md's "Model & Feature Support
** Tiers" table for the evidence behind each tier.
**
** This example, and most of the suite, starts from LA-AIDS: it is the
** one model whose fit cannot fail to converge. Section 5 below fits
** QUAIDS and shows the checks an iterated model needs.
**
** Homogeneity and symmetry are imposed (the default) or dropped together
** with quaidsSetRestrictions(aCtl, "homogeneity+symmetry" or "none"); the
** struct field it writes has a historical misspelling and is kept only for
** compatibility.
** --------------------------------------------------------------------- */

aCtl = quaidsControlCreate();
aCtl.linear = 1;         // no quadratic term
aCtl.maxiter = 1;        // one-step Stone price index: LA-AIDS (Stable)
aCtl = quaidsSetRestrictions(aCtl, "homogeneity+symmetry"); // impose homogeneity and symmetry

/* ---------------------------------------------------------------------
** 3. Fit and read the report
**
** quaidsFit() is silent -- it does 100% of the estimation with no
** console output and returns a quaidsOut struct. printQuaids() then
** reproduces the full estimation-stage report (IV first stage,
** homogeneity-constrained coefficients, overidentification test,
** symmetry test, symmetry-constrained coefficients) from that struct
** alone. Splitting fitting from printing this way is what lets a script
** check the result before deciding whether it is worth printing.
** --------------------------------------------------------------------- */

qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);

call printQuaids(qOut);

print "";
print "Model actually fit: " $+ qOut.model;
print "Symmetry rejected at the 5% level?" qOut.symPval < .05;

/* ---------------------------------------------------------------------
** 4. The one-call alternative
**
** quaids() is the original, backward-compatible entry point: it calls
** quaidsFit(), prints the same estimation report via printQuaids(), and
** additionally prints elasticities at four fixed points (mean/quartiles)
** plus descriptive statistics and the Slutzky diagnostic -- all in one
** call, at the cost of not being able to inspect qOut before it prints.
** Prefer quaidsFit()/printQuaids() (above) in scripts; use quaids() for
** a quick, fully-printed one-liner.
** --------------------------------------------------------------------- */

print "";
print "=== The one-call quaids() wrapper (same fit, fuller printed report) ===";
{ b1, v1, b2, v2 } = quaids(w, intcpt, prices, totexp, instr, aCtl);

/* ---------------------------------------------------------------------
** 5. When you need the quadratic term: iterated QUAIDS, with its checks
**
** The synthetic data here was generated with a real quadratic term, so
** QUAIDS is the "true" model. It is also Experimental: on this library's
** own 200-seed sweep it failed in 76% of runs at default settings,
** either never converging or converging to a wrong answer. Fit it only
** when you need the quadratic term (04_hypothesis_tests.e tests whether
** you do), and never use the result without these checks:
**
**   1. qOut.converged -- the relative change at the last iteration was
**      within aCtl.err (possibly on the last allowed iteration).
**      Necessary, not sufficient: a fit can converge to a wrong fixed
**      point. (A one-step fit, maxiter = 1, always reports 1 with 0
**      iterations; the flag says nothing there.)
**   2. quaidsStabilityDiagnostics(qOut) -- the cheap, struct-only check
**      for visible signs of failure. NO-CAUTION does NOT establish that
**      the fit is right.
**   3. quaidsStabilityMultiStart(...) -- the stronger, opt-in check that
**      refits from several starts. Run it when the result matters.
**
** If the fit does not converge, aCtl.relax < 1 (damping) is the
** documented mitigation; see docs/USAGE_GUIDE.md's "Choosing A Model".
** --------------------------------------------------------------------- */

aCtlQ = quaidsControlCreate();
aCtlQ.linear = 0;        // quadratic term
aCtlQ.maxiter = 100;     // iterate the translog price index
aCtlQ = quaidsSetRestrictions(aCtlQ, "homogeneity+symmetry");
aCtlQ.err = .0001;       // relative parameter-change convergence tolerance

qOutQ = quaidsFit(w, intcpt, prices, totexp, instr, aCtlQ);

print "";
print "=== Iterated QUAIDS (Experimental) ===";
print "Model actually fit: " $+ qOutQ.model;
print "Check 1 -- converged:" qOutQ.converged "  iterations:" qOutQ.iterations "of" aCtlQ.maxiter;

if not qOutQ.converged;
    print "QUAIDS did not converge: do not use this fit. Try aCtl.relax = .5,";
    print "or stay with LA-AIDS.";
else;
    sdOut = quaidsStabilityDiagnostics(qOutQ);
    print "Check 2 -- cheap stability tier: " $+ sdOut.statusLabel;
    if sdOut.status /= 0;
        print "  Visible sign of failure: do not use this fit as is.";
    else;
        print "  No visible caution. Stability is NOT established by this tier.";
    endif;

    msOut = quaidsStabilityMultiStart(w, intcpt, prices, totexp, instr, aCtlQ);
    print "Check 3 -- multi-start tier: " $+ msOut.statusLabel;
    if msOut.startStable;
        print "  No instability observed on the fixed grid (not proof of correctness).";
    else;
        print "  Stability not established: do not treat this fit as routine.";
    endif;

    print "";
    print "Quadratic-term coefficients (lambda), one per equation:";
    print qOutQ.bestB[rows(qOutQ.bestB)-qOutQ.nu, .];
endif;

print "";
print "Next: 02_dataframe_input.e (loading data as a named-column dataframe),";
print "03_preflight_diagnostics.e (screening data before fitting), and the";
print "rest of the suite -- see examples/README.md for the full list.";
