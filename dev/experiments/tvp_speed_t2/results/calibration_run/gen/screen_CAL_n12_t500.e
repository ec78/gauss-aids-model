/*
** t2_screen.template.e -- share-admissibility screen (protocol section 3,
** Phase C's rule). run_t2.ps1 substitutes 2, 500, {7910} and
** 0.01. For each seed, simulates the DGP (no fitting) and reports
** whether every share of all n goods lies strictly inside (0,1).
*/
new;
library cmlmt, tsmt, sslib;
#include t2_includes.inc

n1 = 2;
tobs = 500;
seeds = {7910};
qscale = 0.01;

state0 = _convState0(n1);
trueQ = _convTrueQ(n1, qscale);
trueH = _convTrueH(n1);
format /rd 12,6;
i = 1;
do while i <= rows(seeds);
    { w, prices, totexp, trueStateArr, lxTrue } = _quaidsTVPRawSyntheticDGP(tobs, seeds[i], state0, trueQ, trueH);
    ok = minc(minc(w)) > 0 and maxc(maxc(w)) < 1;
    print "T2_SCREEN n1=" n1 " tobs=" tobs " seed=" seeds[i] " minw=" minc(minc(w)) " maxw=" maxc(maxc(w)) " admissible=" ok;
    i = i + 1;
endo;
print "T2_SCREEN_DONE";
