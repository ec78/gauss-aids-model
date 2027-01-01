/*
** 13_pubtable_reporting.e
**
** Publication-quality LaTeX/Markdown/CSV/RTF/HTML/XLSX table export via
** the optional pubtable adapter (pubtable_quaids.src). This adapter
** ships physically inside the installed quaids package but is not part
** of its lazy-load catalog (a hard compile-time dependency on pubtable's
** own struct types), so it needs an explicit #include after both quaids
** and pubtable are loaded -- see docs/USAGE_GUIDE.md's "Reporting
** (pubtable)" section.
**
** Requires the pubtable package installed. Location-independent: every
** #include below is a bare filename, resolving via the installed
** package's own search path regardless of working directory -- confirmed
** to work launched from the examples/ directory, from any other
** directory via an absolute path, or from the GAUSS GUI. Run via
** `cd examples; tgauss -b -x 13_pubtable_reporting.e`.
*/

new;
library pubtable, quaids;
#include quaids.sdf
#include pubtable_quaids.src
#include pubtable_quaidsext.src
#include example_data.src

{ w, intcpt, prices, totexp, instr } = quaidsExampleData(3000, 204);

aCtl = quaidsControlCreate();
aCtl.linear = 1;         // LA-AIDS (Stable tier): both switches are
aCtl.maxiter = 1;        // needed -- see 01_basic_estimation.e, section 2
aCtl = quaidsSetHomogeneity(aCtl, 1);

qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
qOut = quaidsSetNames(qOut, quaidsExampleGoodNames());   // row/column labels
print "Support tier: " $+ quaidsTier(qOut);

/* ---------------------------------------------------------------------
** 1. A coefficient table straight from a fitted quaidsOut
** --------------------------------------------------------------------- */

coefTbl = ptFromQuaids(qOut);
call ptExport(coefTbl, "quaids_coefficients.tex");
call ptExport(coefTbl, "quaids_coefficients.md");
call ptExport(coefTbl, "quaids_coefficients.csv");

/* ---------------------------------------------------------------------
** 2. Elasticity tables at the sample mean
** --------------------------------------------------------------------- */

{ intcptMean, pricesMean, totexpMean } = quaidsEvalPoint(qOut, prices, totexp);

elasOut = quaidsElasFit(qOut.bestB, qOut.bestV, intcptMean, pricesMean, totexpMean, aCtl);
elasOut.wnam = qOut.wnam;
elasTbls = ptTablesFromQuaidsElas(elasOut);   // 3x1: income, uncompensated, compensated

call ptExport(elasTbls[1], "quaids_income_elasticities.md");
call ptExport(elasTbls[2], "quaids_uncompensated_elasticities.tex");
call ptExport(elasTbls[3], "quaids_compensated_elasticities.csv");

/* ---------------------------------------------------------------------
** 3. A full applied-workflow table bundle in one call
** --------------------------------------------------------------------- */

wfOut = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl);
workflowTbls = ptTablesFromQuaidsWorkflow(wfOut);
call ptExportAll(workflowTbls, "quaids_workflow");

/* ---------------------------------------------------------------------
** 4. Robust (HC) standard errors in the tables (extension module)
** ---------------------------------------------------------------------
** pubtable_quaidsext.src takes a covariance matrix or an SE type, so the
** tables can show robust SEs. It also refuses a fit that did not
** converge and notes the support tier under each table. */

rfOut = quaidsRobustFullFit(qOut, w, prices, totexp, aCtl);
robustTbl = ptFromQuaidsV(qOut, rfOut.bestV, "robust (HC)");
call ptExport(robustTbl, "quaids_workflow_robust_coef.md");

robustTbls = ptTablesFromQuaidsWorkflowV(wfOut, "robust");
call ptExportAll(robustTbls, "quaids_workflow_robust");

print "Exported quaids_coefficients.{tex,md,csv},";
print "quaids_income_elasticities.md, quaids_uncompensated_elasticities.tex,";
print "quaids_compensated_elasticities.csv, and quaids_workflow* table files";
print "(including the robust-SE quaids_workflow_robust* files)";
print "to the current working directory.";
