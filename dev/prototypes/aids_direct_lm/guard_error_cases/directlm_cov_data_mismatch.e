/*
** Expected-failure guard test: the private P2 covariance
** (_quaidsSymMvpCov, quaidsdirectcov.src) must refuse data that do not
** reproduce the fit's first stage (max |x - Z*pi - mOut.u| > 1e-8; here:
** totexp perturbed after the fit by a term outside the span of Z), instead
** of computing a covariance for an estimate of other data.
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

cOut = _quaidsSymMvpCov(mOut, w, intcpt, prices, totexp + .01*cos(seqa(1, 1, rows(totexp))), instr, aCtl, 0);
print "UNEXPECTED: _quaidsSymMvpCov returned instead of refusing";
