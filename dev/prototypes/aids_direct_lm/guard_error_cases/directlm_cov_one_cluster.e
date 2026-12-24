/*
** Expected-failure guard test: the private P2 covariance
** (_quaidsSymMvpCov, quaidsdirectcov.src) must refuse a clusterId with a
** single cluster (the cluster form needs G >= 2).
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
#include ../dev/prototypes/aids_direct_lm/quaidsdirectcov.src;
#include quaidsfixtures.src;

{ w, intcpt, prices, totexp, instr, tp } = _quaidsSyntheticDGP(400, 12345, 0, 1);

struct quaidsControl aCtl;
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.homogenous = 1;

mOut = _quaidsSymMvpFit(w, intcpt, prices, totexp, instr, aCtl);
if mOut.ok /= 1;
    print "UNEXPECTED: setup fit returned no estimate";
    end;
endif;

cOut = _quaidsSymMvpCov(mOut, w, intcpt, prices, totexp, instr, aCtl, ones(rows(w), 1));
print "UNEXPECTED: _quaidsSymMvpCov returned instead of refusing";
