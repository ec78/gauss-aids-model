/*
** Expected-failure guard test (D-C4.3): quaidsWelfareIncidence() must stop on a singleton-PSU stratum with singletonPSU = "error" (guard 6).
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

hw = quaidsHouseholdWelfareFit(b, hh[., 7:8], hh[., 9:12], sc, hh[., 13], aC);
des = _qsfDesign(hh);
des.psu = hh[., 4];
inc = quaidsWelfareIncidence(hw, des, 0);
