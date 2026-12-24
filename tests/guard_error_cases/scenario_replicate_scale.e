/*
** Expected-failure guard test (D-C4.3): quaidsScenarioReplicateFit() must reject a scaleFactor whose length differs from the replicate count (guard 9).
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

struct quaidsControl aC;
struct quaidsSurveyDesign des;
hh = _qsfHouseholds();
aC = quaidsControlCreate();
aC.alpha0 = _qsfAlpha0();
aC.linear = 0;
b = _qsfParams(2);
sc = _qsfScenario(1, hh);

{ w, zi, pr, tx, instr, bT } = quaidsScenarioFixture(1, .02, 1);
aC.linear = 1;
aC.maxiter = 1;
des = _qsfDesign(hh);
rep = quaidsScenarioReplicateFit(w, zi, pr, tx, instr, aC, sc, pr, 0, des, hh[., 6].*ones(1, 3), ones(2, 1));
