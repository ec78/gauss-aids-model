/*
** Expected-failure guard test (stage D, 0.8.0): quaidsFull() must reject shareVars and priceVars of different lengths (was print+stop).
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidsformula.src
#include quaidsfixtures.src;

data = loadd("fixtures/published/blanciforti86_food32.csv");
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
qOut = quaidsFull(data, "wFood1" $| "wFood2" $| "wFood3" $| "wFood4", "pFood1" $| "pFood2" $| "pFood3", "xFood", "xAgg", 0, aCtl);
print "guard did not fire";
