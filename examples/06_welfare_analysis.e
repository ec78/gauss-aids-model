/*
** 06_welfare_analysis.e
**
** Exact compensating variation (CV) and equivalent variation (EV) for a
** hypothetical price change, holding nominal expenditure fixed --
** answers "how much would this household need to be compensated (or
** could be taxed) to leave them exactly as well off as before this
** price change?" Works for any model choice (LA-AIDS, iterated AIDS,
** QUAIDS), no extra package required; LA-AIDS, the Stable model, is
** used here. CV and EV are in money at exp(totexpPt0), the
** geometric-mean expenditure when totexpPt0 is the mean of log
** expenditure, as here. See docs/USAGE_GUIDE.md's
** "Welfare Analysis" section.
**
** Run from the examples/ directory:
**   tgauss -b -x 06_welfare_analysis.e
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

qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);

if not qOut.converged;
    print "quaidsFit() did not converge.";
    end;
endif;

n = qOut.n;
/* the sample-mean evaluation point (intercept block with the constant) */
{ intcptPt, pricesPt0, totexpPt0 } = quaidsEvalPoint(qOut, prices, totexp);

/* ---------------------------------------------------------------------
** Scenario: a 10% price increase on Housing, all else unchanged
** --------------------------------------------------------------------- */

pricesPt1 = pricesPt0;
pricesPt1[2] = pricesPt1[2] + ln(1.10);

wOut = quaidsWelfareFit(qOut.bestB, qOut.bestV, intcptPt, pricesPt0, pricesPt1, totexpPt0, aCtl);
call printQuaidsWelfare(wOut);

print "";
print "CV/EV are positive when the price change REDUCES welfare, negative";
print "when it IMPROVES welfare. CV and EV should always agree with EACH";
print "OTHER in sign (checked below); they are NOT guaranteed to be positive";
print "just because this is a price INCREASE. To first order CV is about";
print "x*w_i*dlnp_i, so its sign follows the FITTED share of the good at the";
print "reference point. This synthetic dataset allows negative shares; when";
print "the fitted Housing share at the mean is negative (printed below), CV/EV";
print "for a Housing price increase come out negative: a property of the fit,";
print "not a sign error in the formula. With real data, check the fitted";
print "shares (quaidsSharesFit) and curvature (quaidsSlutzky; see";
print "10_curvature_imposition.e) at the reference point.";
print "CV sign matches EV sign:" (wOut.cv .> 0) == (wOut.ev .> 0);

/* The fitted shares at the same reference point show which way CV goes. */
sharesPt0 = quaidsSharesFit(qOut.bestB, qOut.bestV, intcptPt, pricesPt0, totexpPt0, aCtl);
print "Fitted Housing share at the reference point:" sharesPt0.w[2];
print "First-order CV, exp(totexpPt0)*w_Housing*ln(1.10):" exp(totexpPt0)*sharesPt0.w[2]*ln(1.10);

/* ---------------------------------------------------------------------
** A sanity check built into the formula itself: no price change at all
** must give exactly zero CV and EV.
** --------------------------------------------------------------------- */

wOutNoChange = quaidsWelfareFit(qOut.bestB, qOut.bestV, intcptPt, pricesPt0, pricesPt0, totexpPt0, aCtl);
print "";
print "CV/EV for pricesPt1 == pricesPt0 (should both be exactly 0):";
print wOutNoChange.cv wOutNoChange.ev;

/* ---------------------------------------------------------------------
** A larger price change, for comparison -- a 25% increase on Housing
** --------------------------------------------------------------------- */

pricesPt2 = pricesPt0;
pricesPt2[2] = pricesPt2[2] + ln(1.25);

wOutBig = quaidsWelfareFit(qOut.bestB, qOut.bestV, intcptPt, pricesPt0, pricesPt2, totexpPt0, aCtl);
print "";
print "10% Housing price increase -- CV:" wOut.cv "  EV:" wOut.ev;
print "25% Housing price increase -- CV:" wOutBig.cv "  EV:" wOutBig.ev;
