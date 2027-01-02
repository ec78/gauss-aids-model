/*
** Expected-failure guard test (stage E, 0.8.0): quaidsSetRestrictions() must refuse anything but "homogeneity+symmetry" or "none" (a bare "homogeneity" would hide that symmetry is imposed too).
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
aCtl = quaidsSetRestrictions(quaidsSetModel(quaidsControlCreate(), "la-aids"), "homogeneity");
print "guard did not fire";
