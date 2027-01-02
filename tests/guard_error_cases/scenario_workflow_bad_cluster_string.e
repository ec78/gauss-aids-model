/*
** Expected-failure guard test (stage E, 0.8.0): quaidsScenarioWorkflowFit() must refuse a clusterId string other than its omitted-argument default.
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
#include ../src/quaidsreplicate.src
#include ../src/quaidsscenario.src
#include quaidsscenariofixtures.src

struct quaidsSurveyDesign des;
struct quaidsScenario sc;
struct quaidsScenarioWorkflowOut scOut;
hh = _qsfHouseholds();
des = _qsfDesign(hh);
grp = quaidsWeightedQuantileGroups(hh[., 13], hh[., 6], 5);
sc = _qsfScenario(3, hh);
{ w, zi, pr, tx, instr, bT } = quaidsScenarioFixture(1, .02, 31);
scOut = quaidsScenarioWorkflowFit(w, zi, pr, tx, instr, quaidsSetModel(quaidsControlCreate(), "la-aids"), sc, des, grp, clusterId="psu");
print "guard did not fire";
