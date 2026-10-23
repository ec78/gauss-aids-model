/*
** b1_gates.e -- B1 premeasurement implementation gates on the Stage 6
** fixture (n1 = 2, tobs 120, seed 7, draft Q, H = 2.5e-5*eye(2), caps
** 500 iterations x 2 minutes), never on the study cell. See PROTOCOL.md
** "Premeasurement gates". Every check prints a B1G_* row; B1G_PASS is 1
** only if all pass.
**
**   G1 unrestricted equivalence: _b1MLEFitReduced (nothing fixed) and
**      _b1ArmFit (one 1x start) reproduce quaidsTVPFit()'s Qfit and
**      retcode exactly.
**   G2 constrained parity: gamma group fixed at the floor; fixed elements
**      returned exactly, CMLMT Fct equals the independently evaluated
**      total LL exactly, the start is valid under _b1FitValid.
**   G3 smoother call: _b1SmoothState1 is deterministic, its LL equals
**      _convLL exactly and its period-nobs smoothed state equals the
**      filtered state exactly.
**   G4 zero-innovation fixture: zero Q and zero draws reproduce the
**      constant state path and y_t = Z_t a1 exactly.
**   G5 seed replay: same seeds give byte-identical data in memory and
**      after a save/load round trip; the streams are separate; the
**      global RNG state is not read or advanced.
**   G6 floor evaluation: the all-floor LL is finite at both floors.
*/
new;
library cmlmt, tsmt, sslib;
#include b1_includes.inc

n1 = 2;
tobs = 120;
trueQ = _convTrueQ(n1, 1);
H = _convTrueH(n1);
k_states = rows(trueQ);
qsc = 0.1*meanc(diag(H));
q0 = qsc*ones(k_states, 1);
{ w, prices, totexp, trueStateArr, lxTrue } = _quaidsTVPRawSyntheticDGP(tobs, 7, _convState0(n1), trueQ, H);

tvpCtl = quaidsTVPControlCreate();
tvpCtl.maxIters = 500;
tvpCtl.maxTime = 2;
struct quaidsTVPOut tvOut;
tvOut = quaidsTVPFit(w, prices, totexp, H, q0, tvpCtl);

n = cols(prices);
pricesRel = prices[., 1:n1] - prices[., n];
lx = _quaidsTVPStoneIndex(w, prices, totexp, n);
Zarr = _quaidsTVPBuildZ(pricesRel, lx, n1);
y = w[., 1:n1];
format /re 24,16;

/* G1 */
struct ssOut rOut;
rOut = _b1MLEFitReduced(Zarr, H, y, q0, n1, zeros(k_states, 1), 500, 2);
g1a = maxc(abs(rOut.final_params - tvOut.Qfit));
{ bi, bll, bq } = _b1ArmFit(Zarr, H, y, n1, zeros(k_states, 1), zeros(k_states, 1), qsc, 1, 9, 0, 2, 500, 2);
g1b = maxc(abs(bq - tvOut.Qfit));
g1 = g1a == 0 and g1b == 0 and rOut.mleResults.retcode == tvOut.mleRetcode and bi == 1;
print "B1G_G1_QFIT_MAXDIFF" g1a;
print "B1G_G1_ARM_MAXDIFF" g1b;
print "B1G_G1_RC" tvOut.mleRetcode rOut.mleResults.retcode;
print "B1G_G1" g1;

/* G2 */
qfl = 1e-12*qsc;
gi = _b1GroupIdx(n1, 2);
fm = zeros(k_states, 1);
fm[gi] = ones(rows(gi), 1);
qs = qsc*ones(k_states, 1);
qs[gi] = qfl*ones(rows(gi), 1);
rOut = _b1MLEFitReduced(Zarr, H, y, qs, n1, fm, 500, 2);
qp = _b1FullQ(rOut.final_params, qs, fm);
llp = _convLL(Zarr, qp, H, y, n1);
g2fix = maxc(abs(qp[gi] - qfl));
g2fct = rOut.mleResults.Fct - llp;
g2ok = _b1FitValid(rOut.mleResults.retcode, llp, qp, qs, fm);
{ bi2, bll2, bq2 } = _b1ArmFit(Zarr, H, y, n1, fm, qfl*fm, qsc, 1, 9, 0, 1, 500, 2);
g2arm = maxc(abs(bq2 - qp));
g2 = g2fix == 0 and g2fct == 0 and g2ok == 1 and g2arm == 0 and bll2 == llp;
print "B1G_G2_FIXDIFF" g2fix;
print "B1G_G2_FCT_MINUS_LL" g2fct;
print "B1G_G2_VALID" g2ok;
print "B1G_G2_ARM_MAXDIFF" g2arm;
print "B1G_G2" g2;

/* G3 */
{ a1, aTs, aTf, lls } = _b1SmoothState1(Zarr, tvOut.Qfit, H, y, n1);
{ a1r, aTsr, aTfr, llsr } = _b1SmoothState1(Zarr, tvOut.Qfit, H, y, n1);
g3ll = lls - _convLL(Zarr, tvOut.Qfit, H, y, n1);
g3rts = maxc(abs(aTs - aTf));
g3rep = maxc(abs(a1 - a1r));
g3 = g3ll == 0 and g3rts == 0 and g3rep == 0 and rows(a1) == k_states and not isinfnanmiss(a1);
print "B1G_G3_LL_DIFF" g3ll;
print "B1G_G3_RTS_END_DIFF" g3rts;
print "B1G_G3_REPEAT_DIFF" g3rep;
print "B1G_G3_A1";
print a1';
print "B1G_G3" g3;

/* G4 */
zs = zeros(tobs-1, k_states);
zo = zeros(tobs, n1);
{ ys, st } = _b1SimPath(Zarr, a1, zeros(k_states, 1), H, zs, zo);
ye = zeros(tobs, n1);
t = 1;
do while t <= tobs;
    ye[t, .] = (arraytomat(Zarr[t, ., .])*a1)';
    t = t + 1;
endo;
g4st = maxc(maxc(abs(st - a1)));
g4y = maxc(maxc(abs(ys - ye)));
{ zs1, zo1 } = _b1SimDraws(tobs, k_states, n1, 9101, 9201);
{ ys2, st2 } = _b1SimPath(Zarr, a1, zeros(k_states, 1), H, zs1, zeros(tobs, n1));
g4st2 = maxc(maxc(abs(st2 - a1)));
g4y2 = maxc(maxc(abs(ys2 - ye)));
g4 = g4st == 0 and g4y == 0 and g4st2 == 0 and g4y2 == 0;
print "B1G_G4_STATE_DIFF" g4st g4st2;
print "B1G_G4_Y_DIFF" g4y g4y2;
print "B1G_G4" g4;

/* G5 */
rndseed 424242;
r1 = rndu(3, 1);
rndseed 424242;
{ ya, sa } = _b1Simulate(Zarr, a1, tvOut.Qfit, H, 9101, 9201);
r2 = rndu(3, 1);
{ yb, sb } = _b1Simulate(Zarr, a1, tvOut.Qfit, H, 9101, 9201);
g5mem = maxc(maxc(abs(ya - yb))) + maxc(maxc(abs(sa - sb)));
save b1gatey = ya;
load yl = b1gatey;
g5io = maxc(maxc(abs(yl - ya)));
g5glob = maxc(abs(r1 - r2));
{ yc, sc } = _b1Simulate(Zarr, a1, tvOut.Qfit, H, 9101, 9202);
g5sepS = maxc(maxc(abs(sc - sa)));
g5sepY = maxc(maxc(abs(yc - ya)));
{ zsA, zoA } = _b1SimDraws(tobs, k_states, n1, 9101, 9201);
{ zsB, zoB } = _b1SimDraws(tobs, k_states, n1, 9102, 9201);
g5sepO = maxc(maxc(abs(zoA - zoB)));
g5sepZ = maxc(maxc(abs(zsA - zsB)));
g5 = g5mem == 0 and g5io == 0 and g5glob == 0 and g5sepS == 0 and g5sepY > 0 and g5sepO == 0 and g5sepZ > 0;
print "B1G_G5_REPLAY_DIFF" g5mem;
print "B1G_G5_SAVELOAD_DIFF" g5io;
print "B1G_G5_GLOBAL_RNG_DIFF" g5glob;
print "B1G_G5_OBSSEED_CHANGES_STATE" g5sepS;
print "B1G_G5_OBSSEED_CHANGES_Y" g5sepY;
print "B1G_G5_STATESEED_CHANGES_OBSDRAWS" g5sepO;
print "B1G_G5_STATESEED_CHANGES_STATEDRAWS" g5sepZ;
print "B1G_G5_YSUM" sumc(sumc(ya));
print "B1G_G5" g5;

/* G6 */
ll12 = _convLL(Zarr, 1e-12*qsc*ones(k_states, 1), H, y, n1);
ll10 = _convLL(Zarr, 1e-10*qsc*ones(k_states, 1), H, y, n1);
g6 = not isinfnanmiss(ll12|ll10);
print "B1G_G6_LL" ll12 ll10 ll10-ll12;
print "B1G_G6" g6;

print "B1G_PASS" (g1 and g2 and g3 and g4 and g5 and g6);
print "B1G_DONE";
