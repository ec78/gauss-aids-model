/*
** Expected-failure guard test (stage C review, needs pubtable): ptFromQuaidsIncidence() must reject an unknown seType selector.
*/

new;
library pubtable;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidsshares.src
#include ../src/quaidstests.src
#include ../src/quaidswelfare.src
#include ../src/quaidsrobust.src
#include ../src/quaidsendog.src
#include ../src/quaidsdiagnostics.src
#include ../src/quaidsstability.src
#include ../src/quaidsworkflow.src
#include ../src/quaidsreplicate.src
#include ../src/quaidsscenario.src
#include ../src/quaidspost.src
#include ../src/pubtable_quaids.src;
#include ../src/pubtable_quaidsext.src;
#include quaidsfixtures.src;

struct quaidsIncidenceOut inc;
tbl = ptFromQuaidsIncidence(inc, "total");
print "guard did not fire";
