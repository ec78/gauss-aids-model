new;
library cmlmt, tsmt, sslib;
#include t1_includes.inc

n1Cell = @N1@; tobs = @TOBS@; seed = @SEED@; harm = @HARM@; qmult = 1;
capIters = 500; capTime = 600; qscale = 0.01;
kCell = 2*n1Cell + n1Cell*(n1Cell+1)/2;
trueQ = _convTrueQ(n1Cell, qscale);
trueH = _convTrueH(n1Cell);
dmode = @DMODE@; llRef = @LLREF@; doShip = @DOSHIP@; capIters = @CAP@;
if dmode == 1;
{ w, prices, totexp, trueStateArr, lxTrue } = _quaidsTVPRawSyntheticDGP(tobs, seed, _convState0(n1Cell), trueQ, trueH);
if harm == 1; H = trueH; else; H = _convStaticH(w, prices, totexp, n1Cell); endif;
else;
    { wFull, intcpt, pricesFull, totexp, instr } = quaidsExampleData(tobs, seed);
    wRaw = wFull[., 1:n1Cell+1];
    w = wRaw ./ sumc(wRaw');
    prices = pricesFull[., 1:n1Cell+1];
    aCtl = quaidsControlCreate();
    aCtl.linear = 1;
    aCtl.homogenous = 1;
    screen off;
    qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
    screen on;
    H = diagrv(eye(n1Cell), qOut.homogSse[1:n1Cell]/qOut.nobs);
    trueQ = 0.1*meanc(diag(H))*ones(kCell, 1);
endif;
qmult = @QMULT@;
q0 = qmult*0.1*meanc(diag(H))*ones(kCell, 1);
n1 = n1Cell;
y = w[., 1:n1];
Zarr = _s0Zarr(w, prices, totexp);
tol = 1e-6*rows(w);
format /re 24,16;

struct cmlmtControl cc;
cc = cmlmtControlCreate;
print "T1_DEFAULTS alg=" cc.algorithm " ls=" cc.lineSearch " covt=" cc.covParType " grad=" cc.gradMethod " hess=" cc.hessMethod " tr=" cc.trustRadius " dirtol=" cc.dirTol;
print "T1_SWITCH" cc.switch';

/* warm-up */
struct ssControl ssW;
ssW = _s0Ctl(Zarr, H, q0, n1, capIters, capTime, 1);
{ llW, dumW } = _s0Eval(sqrt(q0), y, ssW, 0);
{ llW, dumW } = _s0Eval(sqrt(q0), y, ssW, 1);
llTrue = _convLL(Zarr, trueQ, H, y, n1);

/* Per-evaluation unit costs at q0 (10 reps each) */
tA = hsec; i = 1; do while i <= 10; { llW, dumW } = _s0Eval(sqrt(q0), y, ssW, 0); i = i + 1; endo; tPlain = (hsec - tA)/1000;
tA = hsec; i = 1; do while i <= 10; { llW, dumW } = _s0Eval(sqrt(q0), y, ssW, 1); i = i + 1; endo; tGrad = (hsec - tA)/1000;
struct tvpModel tm0;
struct kalmanResult kr0;
tm0 = _quaidsTVPBuildModel(Zarr, diagrv(eye(kCell), q0), H, n1);
kr0 = _quaidsTVPKalmanFit(tm0, y', 1);
tA = hsec; i = 1; do while i <= 10; { aS, pS } = _quaidsTVPSmoothFit(tm0, kr0); i = i + 1; endo; tSmooth = (hsec - tA)/1000;
print "T1_UNIT plain=" tPlain " grad=" tGrad " smooth=" tSmooth;

/* Whole public quaidsTVPFit */
struct quaidsTVPControl tc;
tc = quaidsTVPControlCreate();
tc.maxIters = capIters; tc.maxTime = capTime;
if doShip;
tA = hsec;
tv = quaidsTVPFit(w, prices, totexp, H, q0, tc);
tWhole = (hsec - tA)/100;
qShip = tv.Qfit;
llShip = _convLL(Zarr, qShip, H, y, n1);
print "T1_WHOLE sec=" tWhole " rc=" tv.mleRetcode " ll=" llShip " llTrue=" llTrue;
else;
llShip = llRef; qShip = ones(kCell,1);
endif;

/* variants: mode | alg | switchOff | covt | ls */
V = @VARS@;
iv = 1;
do while iv <= rows(V);
    _t1NUpd = 0; _t1NLfn = 0; _t1NLfnG = 0;
    tA = hsec;
    sO = _t1Fit(Zarr, H, y, q0, n1, capIters, capTime, V[iv, .]');
    tFit = (hsec - tA)/100;
        qf = sO.final_params;
        llf = _convLL(Zarr, qf, H, y, n1);
        tS = hsec;
        { aS, pS } = _quaidsTVPSmoothFit(sO.tvpFinal, sO.kfResults);
        tSm = (hsec - tS)/100;
        print "T1_VAR" iv~V[iv, .]~sO.mleResults.retcode~sO.mleResults.NumIterations~_t1NLfn~_t1NLfnG~_t1NUpd~tFit~(_t1T[1:7]'/100)~tSm~(llf - llShip)~(maxc(abs(qf - qShip))/maxc(abs(qShip)))~(llf - llTrue + tol)~llf;
    iv = iv + 1;
endo;
print "T1_LLSHAPE" _t1LLShape;
print "T1_DONE";
