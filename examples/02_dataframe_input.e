/*
** 02_dataframe_input.e
**
** quaidsFullFit() selects columns from an already-loaded GAUSS dataframe by
** name instead of requiring the caller to assemble plain matrices by
** hand -- useful when your data already lives in a dataframe (e.g. from
** loadd("mydata.csv")). This example builds a small dataframe from the
** same synthetic data as 01_basic_estimation.e and confirms
** quaidsFullFit() reproduces quaidsFit()'s exact output on it. See
** docs/USAGE_GUIDE.md's "Choosing An API" section.
**
** Run from the examples/ directory:
**   tgauss -b -x 02_dataframe_input.e
*/

new;
library quaids;
#include example_data.src

{ w, intcpt, prices, totexp, instr } = quaidsExampleData(3000, 204);
goodNames = quaidsExampleGoodNames();

/* ---------------------------------------------------------------------
** 1. Assemble a dataframe with meaningful column names
**
** shareVars and priceVars are matched BY POSITION (shareVars[i] and
** priceVars[i] must be the same good) -- there is no name-matching
** magic linking "Food" to "Food_Price" automatically, so the two string
** arrays below are built in the same good order deliberately.
** --------------------------------------------------------------------- */

priceNames = goodNames $+ "_Price";

data = asDF(w[.,1], goodNames[1]);
i = 2;
do while i <= rows(goodNames);
    data = dfaddcol(data, goodNames[i], w[.,i]);
    i = i + 1;
endo;

i = 1;
do while i <= rows(goodNames);
    data = dfaddcol(data, priceNames[i], prices[.,i]);
    i = i + 1;
endo;

data = dfaddcol(data, "TotalExpenditure", totexp);
data = dfaddcol(data, "WageIncome", instr);
data = dfaddcol(data, "HouseholdSize", intcpt);

print "Dataframe columns:" getcolnames(data)';
print "Dataframe rows:" rows(data);

/* ---------------------------------------------------------------------
** 2. Fit via quaidsFullFit() -- column names, not column positions.
** The column selections come in quaidsFit()'s order: shares, shifters,
** prices, total expenditure, instruments. (quaidsFull(), the 0.7.0 name,
** took the shifters last; it is deprecated and removed in 1.0.0.)
** --------------------------------------------------------------------- */

aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids");   // LA-AIDS (Stable)
aCtl = quaidsSetRestrictions(aCtl, "homogeneity+symmetry");

qOutFrame = quaidsFullFit(data, goodNames, "HouseholdSize", priceNames,
    "TotalExpenditure", "WageIncome", aCtl);

/* ---------------------------------------------------------------------
** 3. Confirm it matches a direct quaidsFit() call on the same data
** --------------------------------------------------------------------- */

qOutMatrix = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);

print "";
print "quaidsFullFit() converged:" qOutFrame.converged;
print "Max abs difference between quaidsFullFit() and quaidsFit() coefficients:";
print maxc(maxc(abs(qOutFrame.bestB - qOutMatrix.bestB)));
print "(should be exactly 0 -- quaidsFullFit() selects columns, calls quaidsFit() and names the goods from the columns)";

/* ---------------------------------------------------------------------
** 4. If your data has no extra demographic shifters, pass 0
** instead of a string array, matching quaidsFit()'s own intcpt == 0
** convention.
** --------------------------------------------------------------------- */

qOutNoExtra = quaidsFullFit(data, goodNames, 0, priceNames, "TotalExpenditure",
    "WageIncome", aCtl);
print "";
print "quaidsFullFit() with no extra intercept shifters -- nint:" qOutNoExtra.nint;
