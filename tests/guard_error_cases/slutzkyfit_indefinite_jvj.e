/*
** Expected-failure guard test (stage C review): quaidsSlutzkyFit() must reject a covariance whose delta-method product J v J' has a materially negative variance, even when v's own diagonal is positive.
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
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
{ ip, pp, tp0 } = quaidsEvalPoint(qOut, prices, totexp);
/* the gradient of s[1,1] in vec(b), by central differences */
b0 = vec(qOut.bestB);
g = zeros(rows(b0), 1);
k = 1;
do while k <= rows(b0);
    h = 1e-6*maxc(1|abs(b0[k]));
    bp = b0;
    bp[k] = b0[k] + h;
    bm = b0;
    bm[k] = b0[k] - h;
    { sp, wp } = _quaidsSlutzkyPt(reshape(bp, cols(qOut.bestB), rows(qOut.bestB))', ip, pp, tp0, aCtl);
    { sm, wm } = _quaidsSlutzkyPt(reshape(bm, cols(qOut.bestB), rows(qOut.bestB))', ip, pp, tp0, aCtl);
    g[k] = (sp[1, 1] - sm[1, 1])/(2*h);
    k = k + 1;
endo;
u = g/sqrt(g'g);
/* positive diagonal, but indefinite along g: g'vg = -g'g/2 < 0 */
v = eye(rows(b0)) - 1.5*u*u';
print "min diag(v):" minc(diag(v));
sOut = quaidsSlutzkyFit(qOut.bestB, v, ip, pp, tp0, aCtl);
print "guard did not fire";
