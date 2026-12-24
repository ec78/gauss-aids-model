/*
** Expected-failure guard test: the private P2 covariance
** (_quaidsSymMvpCov, quaidsdirectcov.src) must refuse shares w that are
** not the fit's (here: two share columns perturbed after the fit, rows
** still summing to 1), detected by -ln det(Sigma-hat) not reproducing
** mOut.crit, even though x, prices and instr pass the Z check.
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

wBad = w;
wBad[., 1] = w[., 1] + .001*cos(seqa(1, 1, rows(w)));
wBad[., 2] = w[., 2] - .001*cos(seqa(1, 1, rows(w)));
cOut = _quaidsSymMvpCov(mOut, wBad, intcpt, prices, totexp, instr, aCtl, 0);
print "UNEXPECTED: _quaidsSymMvpCov returned instead of refusing";
