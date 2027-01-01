/*
** Expected-failure guard test (stage E, 0.8.0): quaidsSetModel() must refuse an unknown model string and list the accepted ones.
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
aCtl = quaidsSetModel(quaidsControlCreate(), "la-quaids");
print "guard did not fire";
