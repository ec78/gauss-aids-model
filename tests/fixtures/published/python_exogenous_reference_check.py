"""D-C2.3 second open reference (dev/EXOGENOUS_EXPENDITURE_MODE_DESIGN.md 7.2):
statsmodels/numpy versions of the weak-IV statistics and of exogenous LA-AIDS
on Blanciforti86 rows 1-32. Prints the numbers hardcoded in
tests/quaids_weakiv_test.e and tests/quaids_exogenous_published_test.e next
to the R ones. Run from this directory: python -I python_exogenous_reference_check.py
"""
import os
import numpy as np
import pandas as pd
import statsmodels.api as sm

here = os.path.dirname(os.path.abspath(__file__))
B = pd.read_csv(os.path.join(here, "blanciforti86_food32.csv"))
S = pd.read_csv(os.path.join(here, "weakiv_synth_L3.csv"))
np.set_printoptions(precision=12)


def pr(lbl, x):
    print(lbl, ":", " ".join("%.12g" % v for v in np.atleast_1d(np.asarray(x, dtype=float)).ravel()))


def weak(lbl, y, X1, X2, cl=None, w=None):
    X = np.column_stack([np.ones(len(y)), X1, X2])
    X0 = np.column_stack([np.ones(len(y)), X1])
    L = X2.shape[1]
    k1 = X0.shape[1]
    R = np.zeros((L, X.shape[1]))
    R[:, k1:] = np.eye(L)
    mod = sm.WLS(y, X, weights=w) if w is not None else sm.OLS(y, X)
    mod0 = sm.WLS(y, X0, weights=w) if w is not None else sm.OLS(y, X0)
    f = mod.fit()
    f0 = mod0.fit()
    pr(lbl + " partial F classical", f.f_test(R).fvalue)
    fh = mod.fit(cov_type="HC1")
    b = fh.params[k1:]
    pr(lbl + " partial F HC1", b @ np.linalg.solve(fh.cov_params()[k1:, k1:], b) / L)
    if cl is not None:
        fc = mod.fit(cov_type="cluster", cov_kwds={"groups": cl, "use_correction": True, "df_correction": True})
        pr(lbl + " partial F CR1", b @ np.linalg.solve(fc.cov_params()[k1:, k1:], b) / L)
    pr(lbl + " partial R2", (f0.ssr - f.ssr) / f0.ssr)
    pr(lbl + " pi2", f.params[k1:])


lp = np.log(B[["pFood1", "pFood2", "pFood3", "pFood4"]].to_numpy())
lx = np.log(B["xFood"].to_numpy())
lz = np.log(B["xAgg"].to_numpy())[:, None]
cl = np.repeat(np.arange(1, 9), 4)
weak("D1 Blanciforti L=1", lx, lp, lz, cl=cl)
Z = S[["z1", "z2", "z3"]].to_numpy()
X1 = S[["s1", "lp1", "lp2", "lp3"]].to_numpy()
weak("D2 synth L=3", S["lx"].to_numpy(), X1, Z, cl=S["cl"].to_numpy())
weak("D3 synth L=3 weighted", S["lx"].to_numpy(), X1, Z, cl=S["cl"].to_numpy(), w=S["wt"].to_numpy())

# Exogenous LA-AIDS, no restrictions: OLS per equation on 1, log prices,
# lx - Stone(mean shares). Coefficients in GAUSS bestB layout (rows:
# const, gamma_1..4, beta; columns: equations).
w = B[["wFood1", "wFood2", "wFood3", "wFood4"]].to_numpy()
stone = lp @ w.mean(axis=0)
X = np.column_stack([np.ones(32), lp, lx - stone])
bhat = np.linalg.lstsq(X, w, rcond=None)[0]
pr("A3py bestB (row-major: const, g1..g4, beta; cols = equations)", bhat)

# Control-function u coefficients, LA-AIDS, no restrictions
Zf = np.column_stack([np.ones(32), lp, lz])
u = lx - Zf @ np.linalg.lstsq(Zf, lx, rcond=None)[0]
Xc = np.column_stack([X, u])
bc = np.linalg.lstsq(Xc, w, rcond=None)[0]
pr("Cpy u coefficients, no restrictions (eq1..4)", bc[-1, :])

# Endogeneity Wald, LA-AIDS, no restrictions, written from the formulas in
# dev/EXOGENOUS_EXPENDITURE_MODE_DESIGN.md 2.1/3.2 (not from the GAUSS
# code): b = OLS per equation on X = (1, ln p, ln x - Stone, u), equations
# 1..n-1; S = E'E/T; plain V = S (x) (X'X)^-1; generated-regressor term
# O = R'(u'u/T)R with R the u coefficients, D = X~'Z (u row zero), and
# Sigma = S (x) X'X + O (x) D (Z'Z)^-1 D', V = (I (x) (X'X)^-1) Sigma (I (x) (X'X)^-1).
n1 = 3
Wn = w[:, :n1]
E = Wn - Xc @ bc[:, :n1]
T = 32
S = E.T @ E / T
XX = Xc.T @ Xc
XXi = np.linalg.inv(XX)
Rr = bc[-1, :n1][None, :]
O = (u @ u / T) * (Rr.T @ Rr)
D = Xc.T @ Zf
D[-1, :] = 0.0
DZD = D @ np.linalg.inv(Zf.T @ Zf) @ D.T
k = Xc.shape[1]
Vplain = np.kron(S, XXi)
Vcorr = np.kron(np.eye(n1), XXi) @ (np.kron(S, XX) + np.kron(O, DZD)) @ np.kron(np.eye(n1), XXi)
iu = [k * (i + 1) - 1 for i in range(n1)]
r = bc[-1, :n1]
pr("Cpy Wald plain SUR covariance", r @ np.linalg.solve(Vplain[np.ix_(iu, iu)], r))
pr("Cpy Wald generated-regressor corrected (GAUSS bestV formula)", r @ np.linalg.solve(Vcorr[np.ix_(iu, iu)], r))
