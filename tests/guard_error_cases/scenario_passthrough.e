/*
** Expected-failure guard test (D-C4.3): quaidsScenarioAdValorem() must reject a pass-through rate outside [0, 1] (guard 3).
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

sc2 = quaidsScenarioAdValorem("bad", zeros(1, 4), .2~0~0~0, rho=1.5);
