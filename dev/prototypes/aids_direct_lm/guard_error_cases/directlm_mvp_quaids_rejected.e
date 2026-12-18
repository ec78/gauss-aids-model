/*
** Expected-failure guard test: the private symmetric MVP wrapper
** (_quaidsSymMvpFit, quaidsdirectmvp.src) must refuse QUAIDS (aCtl.linear = 0)
** with its own message, before any estimation runs.
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../dev/prototypes/aids_direct_lm/quaidsdirect.src;
#include ../dev/prototypes/aids_direct_lm/quaidsdirectsym.src;
#include ../dev/prototypes/aids_direct_lm/quaidsdirectmvp.src;
#include quaidsfixtures.src;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(400, 12345, 0, 1);

struct quaidsControl aCtl;
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.homogenous = 1;
aCtl.linear = 0;

mOut = _quaidsSymMvpFit(w, intcpt, prices, totexp, instr, aCtl);
print "UNEXPECTED: _quaidsSymMvpFit returned instead of refusing";
