/*
** Expected-failure guard test (D-C2.3): quaidsSetExpenditureMode() must reject a mode string other than "iv" or "exogenous".
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src

aCtl = quaidsControlCreate();
aCtl = quaidsSetExpenditureMode(aCtl, "exog");
print "guard did not fire";
