/*
** 04_hypothesis_tests.e
**
** Standalone Wald tests of the demand-theory restrictions this library
** can otherwise impose by construction: homogeneity, symmetry (jointly
** with homogeneity), and whether the QUAIDS quadratic log-expenditure
** term is actually needed. All three require an UNCONSTRAINED fit
** (aCtl = quaidsSetHomogeneity(aCtl, 0)) -- quaidsFit() itself already
** reports a symmetry-given-homogeneity test as part of a constrained
** fit; these are for testing the restrictions themselves, not assuming
** them. See docs/USAGE_GUIDE.md's "Homogeneity, Symmetry, and
** Overidentification" and "Is QUAIDS Needed?" sections.
**
** The homogeneity and symmetry tests run on LA-AIDS, the Stable model.
** The quadratic-term test needs a model that HAS a quadratic term, so
** section 3 fits iterated QUAIDS (Experimental) and checks it first.
**
** Run from the examples/ directory:
**   tgauss -b -x 04_hypothesis_tests.e
*/

new;
library quaids;
#include example_data.src

{ w, intcpt, prices, totexp, instr } = quaidsExampleData(3000, 204);

aCtl = quaidsControlCreate();
aCtl.linear = 1;          // LA-AIDS (Stable tier): both switches are
aCtl.maxiter = 1;         // needed -- see 01_basic_estimation.e, section 2
aCtl = quaidsSetHomogeneity(aCtl, 0); // UNCONSTRAINED -- required by all three tests

qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);

/* ---------------------------------------------------------------------
** 1. Homogeneity: does each equation's own price coefficients sum to 0?
** --------------------------------------------------------------------- */

{ statH, pvalH, dfH } = quaidsHomogeneityTest(qOut);
print "Model: " $+ qOut.model;
print "Homogeneity test:  chi2(" dfH ") =" statH "  p-value =" pvalH;
if pvalH < .05;
    print "  -> rejected at the 5% level.";
else;
    print "  -> not rejected at the 5% level.";
endif;

/* ---------------------------------------------------------------------
** 2. Joint homogeneity + symmetry
** --------------------------------------------------------------------- */

{ statJ, pvalJ, dfJ } = quaidsJointTest(qOut);
print "";
print "Joint homogeneity+symmetry test:  chi2(" dfJ ") =" statJ "  p-value =" pvalJ;
if pvalJ < .05;
    print "  -> rejected at the 5% level.";
else;
    print "  -> not rejected at the 5% level.";
endif;

/* ---------------------------------------------------------------------
** 3. Is the QUAIDS quadratic term actually needed?
**
** This test needs an unconstrained fit WITH the quadratic term
** (aCtl.linear = 0); it does not itself require iteration. This example
** chooses iterated QUAIDS, which is Experimental, so it checks
** convergence before reading the test (see 01_basic_estimation.e,
** section 5).
**
** The synthetic data here is genuinely QUAIDS (a real, nonzero true
** lambda), so this test SHOULD reject -- a real, non-vacuous check that
** the test has power, not just that it runs.
** --------------------------------------------------------------------- */

aCtlQ = quaidsControlCreate();
aCtlQ.linear = 0;         // QUAIDS -- required for quaidsQuadraticTest
aCtlQ.maxiter = 100;
aCtlQ = quaidsSetHomogeneity(aCtlQ, 0);
aCtlQ.err = .0001;

qOutQ = quaidsFit(w, intcpt, prices, totexp, instr, aCtlQ);

print "";
print "Model: " $+ qOutQ.model;
print "Converged:" qOutQ.converged "  iterations:" qOutQ.iterations;
if not qOutQ.converged;
    print "QUAIDS did not converge; the quadratic-term test needs a converged fit.";
    end;
endif;

{ statQ, pvalQ, dfQ } = quaidsQuadraticTest(qOutQ);
print "";
print "Quadratic-term test:  chi2(" dfQ ") =" statQ "  p-value =" pvalQ;
if pvalQ < .05;
    print "  -> rejected: the quadratic term is needed (expected here -- the";
    print "     synthetic data was generated with a real quadratic term).";
else;
    print "  -> not rejected: insufficient evidence of a quadratic term (not";
    print "     proof that a model without it fits equally well). That supports";
    print "     considering iterated AIDS (linear = 1, same iterated index);";
    print "     choosing LA-AIDS is a separate decision, since it also switches";
    print "     to the Stone index -- see docs/USAGE_GUIDE.md, 'Choosing A Model'.";
endif;

print "";
print "Note: quaidsHomogeneityTest()/quaidsJointTest()/quaidsQuadraticTest()";
print "all error clearly if called on a fit with qOut.homogeneous == 1, and";
print "quaidsQuadraticTest() additionally requires qOut.linear == 0 (an AIDS";
print "fit never estimates a quadratic term, so there is nothing to test).";
