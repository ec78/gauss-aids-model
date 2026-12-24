/*
** t2_job.inc -- the body of one T2 job (protocol section 5), shared by
** t2_fit.template.e (DGP cells) and t2_anchor.template.e (anchor cells).
** The including template sets: mode (1 DGP, 2 anchor), n1Cell, tobs,
** seed, harm, qmult, capIters, capTime, qscale, nRef, and the fit order
** arms (0 = SHIP, 1 = BFGS) and reps.
**
** Order inside the job: (1) the reference probe, nRef plain objective
** evaluations on the Stage 6 fixture; (2) the dataset and start; (3) one
** untimed warm-up objective evaluation per arm; (4) the timed fits in
** the template's fixed order. Then the endpoint summary. Every value is
** printed with format /re 24,16 (17 significant digits, so equal text
** means equal doubles); Qfit and vec(bFinal) are printed one element per
** line so line wrapping cannot change the text.
*/
format /re 24,16;
outwidth 256;

{ refSec, refLL } = _t2RefProbe(nRef);
print "T2_REF_SEC" refSec;
print "T2_REF_LL" refLL;

kCell = 2*n1Cell + n1Cell*(n1Cell+1)/2;
{ w, prices, totexp, H, trueQ } = _t2Data(mode, n1Cell, tobs, seed, harm, qscale);
qShipped = _t2QShipped(H, n1Cell);
q0 = qmult*qShipped;
n1 = n1Cell;
nobs = rows(w);
Zarr = _s0Zarr(w, prices, totexp);
y = w[., 1:n1];
tol = 1e-6*nobs;

print "T2_CONFIG mode=" mode " n1=" n1Cell " tobs=" tobs " seed=" seed " harm=" harm " qmult=" qmult " maxIters=" capIters " maxTime=" capTime " qscale=" qscale " nRef=" nRef;
print "T2_MINW" minc(minc(w));
print "T2_MAXW" maxc(maxc(w));
print "T2_H";
print diag(H);

_t2WarmUp(w, prices, totexp, H, q0, capIters, capTime);

nrun = rows(arms);
qS1 = 0; bS1 = 0; qB1 = 0; bB1 = 0;
rcS = 0; itS = 0; rcB = 0; itB = 0;
detS = 1; detB = 1;
ir = 1;
do while ir <= nrun;
    { Qfit, rc, iters, fct, mxg, bFinal, cmlmtSec, mleSec, chainSec, nUpd } = _t2Chain(w, prices, totexp, H, q0, capIters, capTime, arms[ir]);
    llFit = _convLL(Zarr, Qfit, H, y, n1);
    row = _t2RunRow(arms[ir], reps[ir], rc, iters, nUpd, cmlmtSec, mleSec, chainSec, fct, llFit, mxg, Qfit);
    print "T2_RUN_A" row[1:6];
    print "T2_RUN_B" row[7:12];
    if reps[ir] == 1;
        if arms[ir] == 0;
            qS1 = Qfit; bS1 = bFinal; rcS = rc; itS = iters;
        else;
            qB1 = Qfit; bB1 = bFinal; rcB = rc; itB = iters;
        endif;
    else;
        if arms[ir] == 0;
            detS = detS and maxc(abs(Qfit - qS1)) == 0 and maxc(maxc(abs(bFinal - bS1))) == 0 and rc == rcS and iters == itS;
        else;
            detB = detB and maxc(abs(Qfit - qB1)) == 0 and maxc(maxc(abs(bFinal - bB1))) == 0 and rc == rcB and iters == itB;
        endif;
    endif;
    ir = ir + 1;
endo;

llS = _convLL(Zarr, qS1, H, y, n1);
llB = _convLL(Zarr, qB1, H, y, n1);
if mode == 1;
    llTrue = _convLL(Zarr, trueQ, H, y, n1);
else;
    llTrue = miss(0, 0);
endif;
dqAbs = maxc(abs(qB1 - qS1));
print "T2_TOL" tol;
print "T2_LLTRUE" llTrue;
print "T2_LL_SHIP" llS;
print "T2_LL_BFGS" llB;
print "T2_DQ_REL" dqAbs/maxc(abs(qS1));
print "T2_DB_ABS" maxc(maxc(abs(bB1 - bS1)));
print "T2_NREPS" maxc(reps);
print "T2_DET_SHIP" detS;
print "T2_DET_BFGS" detB;
print "T2_QFIT_SHIP";
print qS1;
print "T2_QFIT_BFGS";
print qB1;
print "T2_BFINAL_SHIP";
print vec(bS1);
print "T2_BFINAL_BFGS";
print vec(bB1);
print "T2_DONE";
