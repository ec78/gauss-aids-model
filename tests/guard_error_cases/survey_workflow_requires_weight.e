/*
** Expected-failure guard test (stage E, 0.8.0): quaidsSurveyWorkflowFit() without weight= (now a keyword argument) must stop and say weight= is required.
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidsstability.src
#include ../src/quaidstests.src
#include ../src/quaidswelfare.src
#include ../src/quaidsrobust.src
#include ../src/quaidsendog.src
#include ../src/quaidsdiagnostics.src
#include ../src/quaidsworkflow.src
#include ../src/quaidssurvey.src
#include quaidsfixtures.src;
struct quaidsWorkflowOut wf;
{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(300, 11, 0, 1);
wf = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, quaidsSetModel(quaidsControlCreate(), "la-aids"));
print "guard did not fire";
