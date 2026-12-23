/*
** b2_gates.e -- B2 S0 implementation gates on the Stage 6 fixture (n1 = 2,
** tobs 120, seed 7, draft Q, H = 2.5e-5*eye(2), caps 500 iterations x 2
** minutes), never on study data. G1-G6 are B1's gates (b1_gates.e) re-run
** unchanged in substance on the COPIED harness (b2_lib.src); G7-G8 are
** B2 additions. Every check prints a B2G_* row; B2G_PASS is 1 only if all
** pass. See PROTOCOL.md "S0 gates".
**
**   G1 unrestricted equivalence: _b2MLEFitReduced (nothing fixed) and
**      _b2ArmFit (one 1x start) reproduce quaidsTVPFit()'s Qfit and
**      retcode exactly.
**   G2 constrained parity: gamma group fixed at the floor; fixed elements
**      returned exactly, CMLMT Fct equals the independently evaluated
**      total LL exactly, the start is valid under _b2FitValid.
**   G3 smoother call: deterministic, LL equals _convLL exactly, period-T
**      smoothed state equals the filtered state exactly, P1 finite and
**      symmetric to 1e-12 relative.
**   G4 zero-innovation fixture: zero Q and zero draws reproduce the
**      constant state path and y_t = Z_t a1 exactly; zero Q with nonzero
**      state draws (the N0 layout) also does.
**   G5 seed replay: same seeds give byte-identical data in memory and
**      after a save/load round trip; streams are separate; the global RNG
**      state is not read or advanced.
**   G6 floor evaluation: the all-floor LL is finite at both floors.
**   G7 copy fidelity: B1's frozen b1_lib.src (included read-only) and
**      b2_lib.src give bit-identical arm endpoints, smoother output and
**      simulated data on the fixture.
**   G8 I2 draw and shift helpers: _b2I2Draw is deterministic, equals
**      a1 + V sqrt(max(ev,0)) .* z (PSD root of sym(P1)) for the
**      init_draw stream, leaves the global RNG untouched, reports the P1
**      spectrum; _b2ShiftY equals a direct loop.
*/
new;
library cmlmt, tsmt, sslib;
#include b2_includes.inc
#include ../tvp_boundary_inference_b1/b1_lib.src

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
tg0 = 9~9~0~0~9;

/* G1 */
struct ssOut rOut;
rOut = _b2MLEFitReduced(Zarr, H, y, q0, n1, zeros(k_states, 1), 500, 2);
g1a = maxc(abs(rOut.final_params - tvOut.Qfit));
{ bi, bll, bq } = _b2ArmFit(Zarr, H, y, n1, zeros(k_states, 1), zeros(k_states, 1), qsc, 1, tg0, 2, 500, 2);
g1b = maxc(abs(bq - tvOut.Qfit));
g1 = g1a == 0 and g1b == 0 and rOut.mleResults.retcode == tvOut.mleRetcode and bi == 1;
print "B2G_G1_QFIT_MAXDIFF" g1a;
print "B2G_G1_ARM_MAXDIFF" g1b;
print "B2G_G1_RC" tvOut.mleRetcode rOut.mleResults.retcode;
print "B2G_G1" g1;

/* G2 */
qfl = 1e-12*qsc;
gi = _b2GroupIdx(n1, 2);
fm = zeros(k_states, 1);
fm[gi] = ones(rows(gi), 1);
qs = qsc*ones(k_states, 1);
qs[gi] = qfl*ones(rows(gi), 1);
rOut = _b2MLEFitReduced(Zarr, H, y, qs, n1, fm, 500, 2);
qp = _b2FullQ(rOut.final_params, qs, fm);
llp = _convLL(Zarr, qp, H, y, n1);
g2fix = maxc(abs(qp[gi] - qfl));
g2fct = rOut.mleResults.Fct - llp;
g2ok = _b2FitValid(rOut.mleResults.retcode, llp, qp, qs, fm);
{ bi2, bll2, bq2 } = _b2ArmFit(Zarr, H, y, n1, fm, qfl*fm, qsc, 1, tg0, 1, 500, 2);
g2arm = maxc(abs(bq2 - qp));
g2 = g2fix == 0 and g2fct == 0 and g2ok == 1 and g2arm == 0 and bll2 == llp;
print "B2G_G2_FIXDIFF" g2fix;
print "B2G_G2_FCT_MINUS_LL" g2fct;
print "B2G_G2_VALID" g2ok;
print "B2G_G2_ARM_MAXDIFF" g2arm;
print "B2G_G2" g2;

/* G3 */
{ a1, P1, aTs, aTf, lls } = _b2SmoothState1(Zarr, tvOut.Qfit, H, y, n1);
{ a1r, P1r, aTsr, aTfr, llsr } = _b2SmoothState1(Zarr, tvOut.Qfit, H, y, n1);
g3ll = lls - _convLL(Zarr, tvOut.Qfit, H, y, n1);
g3rts = maxc(abs(aTs - aTf));
g3rep = maxc(abs(a1 - a1r)) + maxc(maxc(abs(P1 - P1r)));
g3sym = maxc(maxc(abs(P1 - P1')))/maxc(maxc(abs(P1)));
g3 = g3ll == 0 and g3rts == 0 and g3rep == 0 and rows(a1) == k_states and not isinfnanmiss(a1) and not isinfnanmiss(P1) and g3sym <= 1e-12;
print "B2G_G3_LL_DIFF" g3ll;
print "B2G_G3_RTS_END_DIFF" g3rts;
print "B2G_G3_REPEAT_DIFF" g3rep;
print "B2G_G3_P1_ASYM" g3sym;
print "B2G_G3_A1";
print a1';
print "B2G_G3" g3;

/* G4 */
zs = zeros(tobs-1, k_states);
zo = zeros(tobs, n1);
{ ys, st } = _b2SimPath(Zarr, a1, zeros(k_states, 1), H, zs, zo);
ye = zeros(tobs, n1);
t = 1;
do while t <= tobs;
    ye[t, .] = (arraytomat(Zarr[t, ., .])*a1)';
    t = t + 1;
endo;
g4st = maxc(maxc(abs(st - a1)));
g4y = maxc(maxc(abs(ys - ye)));
zs1 = _b2Draw(tobs-1, k_states, 9101);
{ ys2, st2 } = _b2SimPath(Zarr, a1, zeros(k_states, 1), H, zs1, zeros(tobs, n1));
g4st2 = maxc(maxc(abs(st2 - a1)));
g4y2 = maxc(maxc(abs(ys2 - ye)));
g4 = g4st == 0 and g4y == 0 and g4st2 == 0 and g4y2 == 0;
print "B2G_G4_STATE_DIFF" g4st g4st2;
print "B2G_G4_Y_DIFF" g4y g4y2;
print "B2G_G4" g4;

/* G5 */
rndseed 424242;
r1 = rndu(3, 1);
rndseed 424242;
{ ya, sa } = _b2Simulate(Zarr, a1, tvOut.Qfit, H, 9101, 9201);
r2 = rndu(3, 1);
{ yb, sb } = _b2Simulate(Zarr, a1, tvOut.Qfit, H, 9101, 9201);
g5mem = maxc(maxc(abs(ya - yb))) + maxc(maxc(abs(sa - sb)));
save b2gatey = ya;
load yl = b2gatey;
g5io = maxc(maxc(abs(yl - ya)));
g5glob = maxc(abs(r1 - r2));
{ yc, sc } = _b2Simulate(Zarr, a1, tvOut.Qfit, H, 9101, 9202);
g5sepS = maxc(maxc(abs(sc - sa)));
g5sepY = maxc(maxc(abs(yc - ya)));
zoA = _b2Draw(tobs, n1, 9201);
zoB = _b2Draw(tobs, n1, 9201);
zsA = _b2Draw(tobs-1, k_states, 9101);
zsB = _b2Draw(tobs-1, k_states, 9102);
g5sepO = maxc(maxc(abs(zoA - zoB)));
g5sepZ = maxc(maxc(abs(zsA - zsB)));
g5 = g5mem == 0 and g5io == 0 and g5glob == 0 and g5sepS == 0 and g5sepY > 0 and g5sepO == 0 and g5sepZ > 0;
print "B2G_G5_REPLAY_DIFF" g5mem;
print "B2G_G5_SAVELOAD_DIFF" g5io;
print "B2G_G5_GLOBAL_RNG_DIFF" g5glob;
print "B2G_G5_OBSSEED_CHANGES_STATE" g5sepS;
print "B2G_G5_OBSSEED_CHANGES_Y" g5sepY;
print "B2G_G5_STATESEED_CHANGES_OBSDRAWS" g5sepO;
print "B2G_G5_STATESEED_CHANGES_STATEDRAWS" g5sepZ;
print "B2G_G5_YSUM" sumc(sumc(ya));
print "B2G_G5" g5;

/* G6 */
ll12 = _convLL(Zarr, 1e-12*qsc*ones(k_states, 1), H, y, n1);
ll10 = _convLL(Zarr, 1e-10*qsc*ones(k_states, 1), H, y, n1);
g6 = not isinfnanmiss(ll12|ll10);
print "B2G_G6_LL" ll12 ll10 ll10-ll12;
print "B2G_G6" g6;

/* G7 */
{ c1i, c1l, c1q } = _b1ArmFit(Zarr, H, y, n1, fm, qfl*fm, qsc, 0.1|1|10, 0, 0, 1, 500, 2);
{ c2i, c2l, c2q } = _b2ArmFit(Zarr, H, y, n1, fm, qfl*fm, qsc, 0.1|1|10, tg0, 1, 500, 2);
g7arm = maxc(abs(c1q - c2q)) + abs(c1l - c2l) + abs(c1i - c2i);
{ s1a, s1b, s1c, s1d } = _b1SmoothState1(Zarr, c1q, H, y, n1);
{ s2a, s2p, s2b, s2c, s2d } = _b2SmoothState1(Zarr, c1q, H, y, n1);
g7sm = maxc(abs(s1a - s2a)) + maxc(abs(s1b - s2b)) + maxc(abs(s1c - s2c)) + abs(s1d - s2d);
{ yq1, sq1 } = _b1Simulate(Zarr, s1a, c1q, H, 9301, 9401);
{ yq2, sq2 } = _b2Simulate(Zarr, s1a, c1q, H, 9301, 9401);
g7sim = maxc(maxc(abs(yq1 - yq2))) + maxc(maxc(abs(sq1 - sq2)));
g7 = g7arm == 0 and g7sm == 0 and g7sim == 0;
print "B2G_G7_ARM_DIFF" g7arm;
print "B2G_G7_SMOOTH_DIFF" g7sm;
print "B2G_G7_SIM_DIFF" g7sim;
print "B2G_G7" g7;

/* G8 */
rndseed 515151;
r1 = rndu(3, 1);
rndseed 515151;
{ d1, ok1, e1 } = _b2I2Draw(a1, P1, 9501);
r2 = rndu(3, 1);
{ d2, ok2, e2 } = _b2I2Draw(a1, P1, 9501);
z8 = _b2Draw(k_states, 1, 9501);
{ ev8, vv8 } = eighv(0.5*(P1 + P1'));
de = a1 + vv8*(sqrt(maxv(ev8, 0)).*z8);
{ d3, ok3, e3 } = _b2I2Draw(a1, P1, 9502);
g8det = maxc(abs(d1 - d2)) + maxc(abs(d1 - de));
g8glob = maxc(abs(r1 - r2));
g8sep = maxc(abs(d3 - d1));
cv = seqa(1, 1, k_states)/100;
ysh = _b2ShiftY(Zarr, y, cv);
ye = y;
t = 1;
do while t <= tobs;
    ye[t, .] = y[t, .] + (arraytomat(Zarr[t, ., .])*cv)';
    t = t + 1;
endo;
g8sh = maxc(maxc(abs(ysh - ye)));
g8 = ok1 == 1 and ok2 == 1 and ok3 == 1 and g8det == 0 and g8glob == 0 and g8sep > 0 and g8sh == 0;
print "B2G_G8_DRAW_DET_DIFF" g8det;
print "B2G_G8_GLOBAL_RNG_DIFF" g8glob;
print "B2G_G8_SEED_CHANGES_DRAW" g8sep;
print "B2G_G8_SHIFT_DIFF" g8sh;
print "B2G_G8_P1_EVMIN_EVMAX_RANK" e1;
print "B2G_G8" g8;

print "B2G_PASS" (g1 and g2 and g3 and g4 and g5 and g6 and g7 and g8);
print "B2G_DONE";
