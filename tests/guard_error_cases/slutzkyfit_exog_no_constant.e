/*
** Expected-failure guard test (stage C review): quaidsSlutzkyFit() on an exogenous fit must reject a point with the constant left out (raw shifter first), instead of shifting the coefficient layout.
*/

new;
#include ../src/quaids.sdf;
#include ../src/quaidsutil.src
#include ../src/quaidsiv.src
#include ../src/quaidselas.src
#include ../src/quaidsshares.src
#include ../src/quaidsslutzky.src
#include ../src/quaids.src;
#include ../src/quaidsrobust.src
#include ../src/quaidsendog.src
#include ../src/quaidsformula.src
#include ../src/quaidspost.src
#include ../src/quaidsslutzkyfit.src
#include ../src/quaidsdata.src
#include quaidsfixtures.src;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(200, 11, 0, 1);
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
m_ = meanc(intcpt~prices~totexp);
sOut = quaidsSlutzkyFit(qOut.bestB, qOut.bestV, m_[1], m_[2:6], m_[7], aCtl);
print "guard did not fire";
