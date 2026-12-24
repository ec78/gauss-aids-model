# scenario_reference.py
#
# Independent Python reference for the D-C4 distributional scenario engine
# (dev/SCENARIO_ENGINE_DESIGN.md, section 7.2, check R1).
#
# Written by a different agent from the D-C4.3 implementer, from the
# published formulas and sections 3 and 7 of the design document only.
# No GAUSS implementation code was read while writing it.
#
# Dependencies: Python 3 standard library, numpy, scipy. Run with -I
# (isolated mode), from any directory:
#
#   python -I scenario_reference.py --self-test
#   python -I scenario_reference.py --fixture-dir <dir> --out <dir>
#
# --self-test runs small synthetic cases with hand-checkable answers and
# independent numerical routes (root finding, quadrature, finite
# differences); it exits non-zero on any failure.
#
# --fixture-dir reads the fixture exported to CSV (format: see README.md
# next to this file) and writes the reference numbers.
#
# ---------------------------------------------------------------------------
# FORMULAS AND SOURCES
# ---------------------------------------------------------------------------
#
# Notation: household h, n goods, log prices p (absolute, natural log),
# log total expenditure lnx, intercept shifters z_h = (1, z_h1..z_hK).
#
# [F1] Price aggregators (Banks, Blundell and Lewbel 1997, eq. (9)-(10);
#      Deaton and Muellbauer 1980 for a(p)). With demographic translation
#      of the intercepts (design section 3: a(p) includes z_h' A p),
#        alpha_h   = A' z_h                    (A is (1+K) x n)
#        a_h(p)    = alpha0 + alpha_h' p + 0.5 p' G p
#        b(p)      = exp(beta' p)
#        lambda(p) = lambda' p
#
# [F2] Indirect utility (BBL 1997, eq. (12)):
#        ln V(x,p) = [ b(p) / (ln x - a(p)) + lambda(p) ]^(-1)
#      written here as L/(b + lambda(p) L), L = ln x - a(p), which is
#      algebraically identical and finite when L = 0 is approached.
#
# [F3] Expenditure function, the inverse of [F2] in ln x:
#        ln e(u,p) = a(p) + b(p) / (1/u - lambda(p))
#      For lambda = 0 (AIDS) this is a(p) + u b(p) (Deaton-Muellbauer 1980).
#
# [F4] Exact welfare measures, nominal expenditure fixed, positive = loss
#      (design section 3; Deaton and Muellbauer 1980, ch. 7):
#        u0 = ln V(x, p0),  u1 = ln V(x, p1)
#        CV = e(u0, p1) - x,  EV = x - e(u1, p0)
#
# [F5] Marshallian budget shares (BBL 1997, eq. (13)):
#        w_i = alpha_hi + sum_j G_ij p_j + beta_i L + (lambda_i / b(p)) L^2
#
# [F6] Share derivatives (BBL 1997, section on elasticities; Poi 2012):
#        mu_i  = dw_i/dlnx  = beta_i + 2 (lambda_i / b) L
#        mu_ij = dw_i/dlnp_j = G_ij - mu_i (alpha_hj + (Gs p)_j)
#                              - (lambda_i beta_j / b) L^2
#      Gs = (G + G')/2 is the symmetric part (da/dlnp_j = alpha_hj +
#      (Gs p)_j for the quadratic form in [F1]; equal to G p when symmetry
#      holds). Uncompensated and expenditure elasticities:
#        e_ij = mu_ij / w_i - delta_ij,   e_i = mu_i / w_i + 1
#      Compensated (Hicksian) elasticities, Slutsky equation in elasticity
#      form: Ec_ij = e_ij + e_i w_j.
#
# [F7] Approximations (Banks, Blundell and Lewbel 1996, eq. (2)-(4); design
#      section 3.3). With r_h = exp(p1_h - p0_h) - 1 and base shares w0_h
#      (at x_h, p0_h):
#        CV1_h = x_h * w0_h' r_h                                  (first order)
#        CV2_h = x_h * ( w0_h' r_h
#                        + 0.5 * sum_ij w0_hi Ec_hij r_hi r_hj )  (second order)
#      This is the second-order Taylor expansion of e(u0, P) in price LEVELS
#      P, since d2e/dP_i dP_j * P_i P_j = x w_i Ec_ij at the base point.
#
# [F8] Validity flags (design section 3.1): |L0|<1e-10 or |L1|<1e-10 type
#      blow-ups (|ln x - a(p)| < 1e-10 at p0 or p1), QUAIDS denominator
#      |1/u - lambda(p)| < 1e-10 at either expenditure-function evaluation,
#      non-finite CV/EV, base shares outside [0,1]. Invalid households are
#      excluded from all aggregates and their weight share is reported.
#
# [F9] Weighted quantile groups (design section 3.4). Weighted empirical
#      CDF F(y) = sum_{j: y_j <= y} s_j / sum_j s_j. Cut points
#        c_g = min{ y_j : F(y_j) >= g/k },   g = 1..k-1
#      and group(h) = 1 + #{g : y_h > c_g}. Households tied at a cut point
#      therefore stay in the lower group. Valid AND invalid households are
#      ranked (grouping uses y only). The fixture uses y = lnx.
#      The comparison F >= g/k is done with a relative slack of 1e-12 so a
#      cumulative share that equals g/k up to rounding counts as reaching it.
#
# [F10] Weighted totals and ratio estimators by group (Lohr 2022, ch. 4 and
#      14.3; design section 3.4). d_gh = 1 if h in group g and valid.
#        N_g = sum s d,  n_g = sum d,  T_g = sum s d y,  X_g = sum s d x
#        mean_g      = T_g / N_g
#        ratio_g     = T_g / X_g                  (ratio of totals)
#        meanratio_g = sum s d (y/x) / N_g        (mean of household ratios)
#        share_g     = T_g / T                    (T = overall total)
#
# [F11] Linearization (Woodruff 1971; Wolter 2007, ch. 6; Lohr 2022,
#      sections 9.1 and 14.3). Domain estimation by zeroing (Lohr 2022,
#      section 14.3: the domain indicator is folded into the variable, the
#      design is not subset). Linearized household scores:
#        total      : z_h = s_h d_h y_h
#        mean       : z_h = s_h d_h (y_h - mean_g) / N_g
#        ratio      : z_h = s_h d_h (y_h - ratio_g x_h) / X_g
#        meanratio  : z_h = s_h d_h (y_h/x_h - meanratio_g) / N_g
#        share      : z_h = s_h v_h (d_h y_h - share_g y_h) / T
#                     (v_h = valid indicator; ratio of T_g to T)
#
# [F12] Stratified multistage variance, with-replacement first stage plus
#      FPC (Wolter 2007, eq. 6.4.1 / section 2.4; Lohr 2022, eq. 6.x
#      ultimate-cluster estimator; design section 3.5(b)):
#        z_sc = sum of z_h over PSU c in stratum s
#        V = sum_s (1 - f_s) n_s/(n_s - 1) sum_c (z_sc - zbar_s)^2
#      n_s = number of PSUs in stratum s in the FULL design (domains do not
#      change it). f_s: fpc column; if fpc <= 1 it is the sampling fraction,
#      if fpc > 1 it is the stratum PSU population count, f_s = n_s / fpc;
#      absent => f_s = 0. PSU identity is (stratum, psu), so PSU codes may
#      repeat across strata.
#      Singleton strata (n_s = 1): "error" (default), "certainty"
#      (contributes 0), "centered" ((1 - f_s)(z_sc - zbar)^2, zbar = mean
#      of all PSU totals in the design, the R survey "adjust" rule).
#      SE = sqrt(V).
#
# References
#   Banks, J., Blundell, R. and Lewbel, A. (1996), Economic Journal 106,
#     1227-1241.
#   Banks, J., Blundell, R. and Lewbel, A. (1997), Review of Economics and
#     Statistics 79(4), 527-539.
#   Deaton, A. and Muellbauer, J. (1980), Economics and Consumer Behavior.
#   Lohr, S. L. (2022), Sampling: Design and Analysis, 3rd ed., CRC.
#   Poi, B. P. (2012), Easy demand-system estimation with quaids, Stata
#     Journal 12(3), 433-446 (elasticity formulas with demographics).
#   Wolter, K. M. (2007), Introduction to Variance Estimation, 2nd ed.
#   Woodruff, R. S. (1971), JASA 66, 411-414.

import argparse
import csv
import json
import math
import os
import sys

import numpy as np
from scipy import optimize

EPS_BLOWUP = 1e-10
STATS = ("total", "mean", "ratio", "meanratio", "share")
MEASURES = ("cv", "ev", "cv1", "cv2")


# ---------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------

class Model:
    """QUAIDS/AIDS parameters. A: (1+K) x n intercepts (row 0 = alpha),
    G: n x n, beta: n, lam: n (zeros for AIDS), alpha0: scalar."""

    def __init__(self, A, G, beta, lam, alpha0):
        self.A = np.atleast_2d(np.asarray(A, float))
        self.G = np.asarray(G, float)
        self.beta = np.asarray(beta, float).ravel()
        self.lam = np.asarray(lam, float).ravel()
        self.alpha0 = float(alpha0)
        self.n = self.G.shape[0]
        self.Gs = 0.5 * (self.G + self.G.T)

    # [F1]
    def alpha_h(self, Z):
        return Z @ self.A                                   # H x n

    def a(self, Z, P):
        al = self.alpha_h(Z)
        return (self.alpha0 + np.sum(al * P, axis=1)
                + 0.5 * np.einsum("hi,ij,hj->h", P, self.G, P))

    def b(self, P):
        return np.exp(P @ self.beta)

    def lamp(self, P):
        return P @ self.lam

    # [F2]
    def lnV(self, Z, P, lnx):
        L = lnx - self.a(Z, P)
        return L / (self.b(P) + self.lamp(P) * L), L

    # [F3]
    def lne(self, Z, P, u):
        den = 1.0 / u - self.lamp(P)
        return self.a(Z, P) + self.b(P) / den, den

    # [F5]
    def shares(self, Z, P, lnx):
        L = lnx - self.a(Z, P)
        b = self.b(P)
        return (self.alpha_h(Z) + P @ self.G.T + np.outer(L, self.beta)
                + np.outer(L ** 2 / b, self.lam))

    # [F6]
    def comp_elas(self, Z, P, lnx):
        """H x n x n compensated elasticities Ec[h, i, j]."""
        L = lnx - self.a(Z, P)
        b = self.b(P)
        w = self.shares(Z, P, lnx)
        mu = self.beta[None, :] + 2.0 * np.outer(L / b, self.lam)    # H x n
        da = self.alpha_h(Z) + P @ self.Gs                           # H x n
        muij = (self.G[None, :, :] - mu[:, :, None] * da[:, None, :]
                - (L ** 2 / b)[:, None, None]
                * np.outer(self.lam, self.beta)[None, :, :])
        eye = np.eye(self.n)[None, :, :]
        eu = muij / w[:, :, None] - eye
        ei = mu / w + 1.0
        return eu + ei[:, :, None] * w[:, None, :], w


def household_welfare(m, Z, P0, P1, lnx):
    """[F4], [F7], [F8]. Returns dict of H-vectors."""
    x = np.exp(lnx)
    u0, L0 = m.lnV(Z, P0, lnx)
    u1, L1 = m.lnV(Z, P1, lnx)
    lne01, den01 = m.lne(Z, P1, u0)
    lne10, den10 = m.lne(Z, P0, u1)
    with np.errstate(all="ignore"):
        cv = np.exp(lne01) - x
        ev = x - np.exp(lne10)
    Ec, w0 = m.comp_elas(Z, P0, lnx)
    r = np.expm1(P1 - P0)
    lin = np.sum(w0 * r, axis=1)
    quad = 0.5 * np.einsum("hi,hij,hi,hj->h", w0, Ec, r, r)
    cv1 = x * lin
    cv2 = x * (lin + quad)

    flag_blowup = ((np.abs(L0) < EPS_BLOWUP) | (np.abs(L1) < EPS_BLOWUP)
                   | (np.abs(den01) < EPS_BLOWUP)
                   | (np.abs(den10) < EPS_BLOWUP))
    flag_nonfinite = ~(np.isfinite(cv) & np.isfinite(ev))
    flag_share = np.any((w0 < 0.0) | (w0 > 1.0), axis=1)
    valid = ~(flag_blowup | flag_nonfinite | flag_share)
    out = dict(x=x, u0=u0, u1=u1, cv=cv, ev=ev, cv1=cv1, cv2=cv2,
               valid=valid, flag_blowup=flag_blowup,
               flag_nonfinite=flag_nonfinite, flag_share=flag_share)
    for k in MEASURES:
        out[k] = np.where(valid, out[k], np.nan)
    return out


# ---------------------------------------------------------------------------
# Grouping [F9]
# ---------------------------------------------------------------------------

def weighted_quantile_groups(y, s, k):
    y = np.asarray(y, float)
    s = np.asarray(s, float)
    order = np.argsort(y, kind="mergesort")
    ys, ss = y[order], s[order]
    cum = np.cumsum(ss)
    tot = cum[-1]
    # F at each value: cumulative weight up to the LAST tied observation
    idx_last = np.searchsorted(ys, ys, side="right") - 1
    F = cum[idx_last] / tot
    cuts = []
    for g in range(1, k):
        target = g / k
        ok = F >= target * (1.0 - 1e-12)
        cuts.append(ys[np.argmax(ok)])
    cuts = np.array(cuts)
    grp = 1 + np.sum(y[:, None] > cuts[None, :], axis=1)
    return grp.astype(int), cuts


# ---------------------------------------------------------------------------
# Aggregation [F10] and design variance [F11]-[F12]
# ---------------------------------------------------------------------------

class Design:
    def __init__(self, strata, psu, fpc=None, singleton="error"):
        strata = np.asarray(strata)
        psu = np.asarray(psu)
        keys = list(zip(strata.tolist(), psu.tolist()))
        ukeys = sorted(set(keys))
        kidx = {k: i for i, k in enumerate(ukeys)}
        self.psu_index = np.array([kidx[k] for k in keys])
        self.psu_stratum = np.array([k[0] for k in ukeys])
        self.strata = sorted(set(self.psu_stratum.tolist()))
        self.n_s = {s: int(np.sum(self.psu_stratum == s)) for s in self.strata}
        self.f_s = {}
        for s in self.strata:
            if fpc is None:
                self.f_s[s] = 0.0
                continue
            vals = np.unique(np.asarray(fpc, float)[strata == s])
            if vals.size != 1:
                raise ValueError("fpc not constant within stratum %r" % (s,))
            v = float(vals[0])
            self.f_s[s] = v if v <= 1.0 else self.n_s[s] / v
        self.singleton = singleton
        single = [s for s in self.strata if self.n_s[s] == 1]
        if single and singleton == "error":
            raise ValueError("singleton-PSU strata: %r" % (single,))

    def variance(self, z):
        zc = np.bincount(self.psu_index, weights=z,
                         minlength=self.psu_stratum.size)
        zbar_all = zc.mean()
        V = 0.0
        for s in self.strata:
            sel = self.psu_stratum == s
            ns = self.n_s[s]
            fs = self.f_s[s]
            if ns > 1:
                d = zc[sel] - zc[sel].mean()
                V += (1.0 - fs) * ns / (ns - 1.0) * np.sum(d * d)
            elif self.singleton == "centered":
                d = zc[sel] - zbar_all
                V += (1.0 - fs) * np.sum(d * d)
            # certainty: contributes 0
        return V


def aggregate(y, x, s, valid, groups, design):
    """[F10]-[F12] for one measure y. groups: H int vector (0 = overall
    computed separately). Returns {label: {stat: value, se_stat: SE}}."""
    v = valid.astype(float)
    y0 = np.where(valid, y, 0.0)
    x0 = np.where(valid, x, 0.0)
    T = np.sum(s * v * y0)
    res = {}
    labels = [("overall", np.ones_like(v, dtype=bool))]
    for g in sorted(set(np.asarray(groups).tolist())):
        labels.append((str(g), np.asarray(groups) == g))
    for lab, ing in labels:
        d = ing.astype(float) * v
        Ng = np.sum(s * d)
        ng = np.sum(d)
        Tg = np.sum(s * d * y0)
        Xg = np.sum(s * d * x0)
        rat = np.divide(y0, x0, out=np.zeros_like(y0), where=d > 0)
        mean = Tg / Ng
        ratio = Tg / Xg
        mr = np.sum(s * d * rat) / Ng
        share = Tg / T
        excl = np.sum(s * ing * (1 - v)) / np.sum(s * ing)
        z = {
            "total": s * d * y0,
            "mean": s * d * (y0 - mean) / Ng,
            "ratio": s * d * (y0 - ratio * x0) / Xg,
            "meanratio": s * d * (rat - mr) / Ng,
            "share": s * v * (d * y0 - share * y0) / T,
        }
        r = dict(N=Ng, n=int(round(ng)), total=Tg, xtotal=Xg, mean=mean,
                 ratio=ratio, meanratio=mr, share=share,
                 excluded_weight_share=excl)
        if design is not None:
            for st in STATS:
                r["se_" + st] = math.sqrt(design.variance(z[st]))
        res[lab] = r
    return res


def run_all(m, Z, P0, P1, lnx, s, groups, design):
    hh = household_welfare(m, Z, P0, P1, lnx)
    agg = {k: aggregate(hh[k], hh["x"], s, hh["valid"], groups, design)
           for k in MEASURES}
    return hh, agg


# ---------------------------------------------------------------------------
# Independent numerical routes used only by the self-test
# ---------------------------------------------------------------------------

def lne_by_root(m, z, p, u, lnx_guess):
    """Solve ln V(e, p) = u for ln e by brentq (no use of [F3])."""
    Z = z[None, :]
    P = p[None, :]
    f = lambda t: m.lnV(Z, P, np.array([t]))[0][0] - u
    lo, hi = lnx_guess - 1.0, lnx_guess + 1.0
    while f(lo) > 0:
        lo -= 1.0
    while f(hi) < 0:
        hi += 1.0
    return optimize.brentq(f, lo, hi, xtol=1e-14, rtol=4 * np.finfo(float).eps,
                           maxiter=500)


def cv_by_path_integral(m, z, p0, p1, lnx, nodes=40):
    """ln e(u0,p1) - ln x = int_0^1 w^H(p(s),u0)'(p1-p0) ds, w^H from the
    Marshallian shares [F5] evaluated at the compensated ln e, which is
    obtained by root finding (Shephard's lemma route; design check K2)."""
    Z = z[None, :]
    u0 = m.lnV(Z, p0[None, :], np.array([lnx]))[0][0]
    t, wq = np.polynomial.legendre.leggauss(nodes)
    sgrid = 0.5 * (t + 1.0)
    acc = 0.0
    for sk, wk in zip(sgrid, wq):
        p = p0 + sk * (p1 - p0)
        le = lne_by_root(m, z, p, u0, lnx)
        w = m.shares(Z, p[None, :], np.array([le]))[0]
        acc += 0.5 * wk * np.dot(w, p1 - p0)
    return math.exp(lnx) * (math.exp(acc) - 1.0)


# ---------------------------------------------------------------------------
# Self-test
# ---------------------------------------------------------------------------

def synthetic_model():
    n = 3
    A = np.array([[0.40, 0.35, 0.25],
                  [0.03, -0.01, -0.02],
                  [-0.02, 0.01, 0.01]])
    G = np.array([[0.05, -0.03, -0.02],
                  [-0.03, 0.06, -0.03],
                  [-0.02, -0.03, 0.05]])
    beta = np.array([-0.06, 0.02, 0.04])
    lam = np.array([0.008, -0.005, -0.003])
    return Model(A, G, beta, lam, alpha0=1.5)


def synthetic_households(H=12, seed=1):
    rng = np.random.default_rng(seed)
    Z = np.column_stack([np.ones(H), rng.normal(size=H), rng.normal(size=H)])
    P0 = rng.normal(scale=0.1, size=(H, 3))
    lnx = 3.0 + rng.normal(scale=0.3, size=H)
    d = np.array([0.10, -0.05, 0.02])
    P1 = P0 + d
    return Z, P0, P1, lnx


class Checker:
    def __init__(self):
        self.nfail = 0
        self.n = 0

    def ok(self, name, cond, detail=""):
        self.n += 1
        if cond:
            print("PASS", name, detail)
        else:
            self.nfail += 1
            print("FAIL", name, detail)


def relerr(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    return float(np.max(np.abs(a - b) / np.maximum(np.abs(b), 1e-300)))


def self_test():
    c = Checker()

    # S1 Cobb-Douglas closed form (design K1): G=beta=lam=0.
    m = synthetic_model()
    cd = Model(m.A, np.zeros((3, 3)), np.zeros(3), np.zeros(3), 1.5)
    Z, P0, P1, lnx = synthetic_households()
    hh = household_welfare(cd, Z, P0, P1, lnx)
    al = Z @ cd.A
    dlt = P1 - P0
    x = np.exp(lnx)
    cv_cf = x * (np.exp(np.sum(al * dlt, 1)) - 1.0)
    ev_cf = x * (1.0 - np.exp(-np.sum(al * dlt, 1)))
    c.ok("S1 Cobb-Douglas CV closed form", relerr(hh["cv"], cv_cf) < 1e-12,
         "%.2e" % relerr(hh["cv"], cv_cf))
    c.ok("S1 Cobb-Douglas EV closed form", relerr(hh["ev"], ev_cf) < 1e-12,
         "%.2e" % relerr(hh["ev"], ev_cf))

    # S2 Zero scenario (design I5).
    hz = household_welfare(m, Z, P0, P0.copy(), lnx)
    # CV1/CV2 are exactly 0 (r = 0); CV/EV round-trip through ln V and
    # ln e, so they are 0 up to floating-point rounding of exp(log(x)).
    zmax = max(float(np.max(np.abs(hz[k]) / np.exp(lnx))) for k in MEASURES)
    c.ok("S2 zero scenario", zmax < 1e-14 and
         np.max(np.abs(hz["cv1"])) == 0.0 and np.max(np.abs(hz["cv2"])) == 0.0,
         "%.2e" % zmax)

    # S3 Inverse property: ln V(e(u0,p1), p1) = u0.
    hq = household_welfare(m, Z, P0, P1, lnx)
    le, _ = m.lne(Z, P1, hq["u0"])
    uback, _ = m.lnV(Z, P1, le)
    c.ok("S3 V(e(u,p),p)=u", relerr(uback, hq["u0"]) < 1e-13,
         "%.2e" % relerr(uback, hq["u0"]))

    # S4 Shephard route, Gauss-Legendre 40 nodes + root finding (K2).
    cvpi = np.array([cv_by_path_integral(m, Z[h], P0[h], P1[h], lnx[h])
                     for h in range(Z.shape[0])])
    c.ok("S4 CV path integral (QUAIDS)", relerr(hq["cv"], cvpi) < 1e-10,
         "%.2e" % relerr(hq["cv"], cvpi))

    # S5 EV by root finding (K3).
    evr = np.array([x[h] - math.exp(lne_by_root(m, Z[h], P0[h],
                                                hq["u1"][h], lnx[h]))
                    for h in range(Z.shape[0])])
    c.ok("S5 EV root finding", relerr(hq["ev"], evr) < 1e-10,
         "%.2e" % relerr(hq["ev"], evr))

    # S6 Compensated elasticities vs finite differences of ln e(u0, p):
    #    d2 ln e / dlnp_i dlnp_j = w_i (Ec_ij + delta_ij - w_j).
    Ec, w0 = m.comp_elas(Z, P0, lnx)
    h = 3
    zh, ph, u0h = Z[h:h + 1], P0[h], hq["u0"][h]
    step = 1e-4
    Hn = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            def f(di, dj):
                p = ph.copy()
                p[i] += di
                p[j] += dj
                return m.lne(zh, p[None, :], np.array([u0h]))[0][0]
            Hn[i, j] = (f(step, step) - f(step, -step) - f(-step, step)
                        + f(-step, -step)) / (4 * step * step)
    wh = w0[h]
    Ha = wh[:, None] * (Ec[h] + np.eye(3) - wh[None, :])
    c.ok("S6 Hicksian elasticities vs FD Hessian of ln e",
         np.max(np.abs(Ha - Hn)) < 1e-6, "%.2e" % np.max(np.abs(Ha - Hn)))
    # Shephard: d ln e / dlnp = w at base point.
    gn = np.array([(m.lne(zh, (ph + step * np.eye(3)[i])[None, :],
                          np.array([u0h]))[0][0]
                    - m.lne(zh, (ph - step * np.eye(3)[i])[None, :],
                            np.array([u0h]))[0][0]) / (2 * step)
                   for i in range(3)])
    c.ok("S6 Shephard gradient = shares", np.max(np.abs(gn - wh)) < 1e-8,
         "%.2e" % np.max(np.abs(gn - wh)))
    # Homogeneity/adding-up of Hicksian elasticities (G rows/cols sum 0,
    # symmetric): sum_j Ec_ij = 0.
    c.ok("S6 sum_j Ec_ij = 0", np.max(np.abs(Ec.sum(axis=2))) < 1e-12,
         "%.2e" % np.max(np.abs(Ec.sum(axis=2))))

    # S7 Approximation orders (I4): log-log slopes 2 and 3.
    d = np.array([0.10, -0.05, 0.02])
    e1, e2 = [], []
    for k in range(3, 7):
        hk = household_welfare(m, Z, P0, P0 + d / 2 ** k, lnx)
        e1.append(np.max(np.abs(hk["cv1"] - hk["cv"])))
        e2.append(np.max(np.abs(hk["cv2"] - hk["cv"])))
    s1 = np.polyfit(np.log(0.5 ** np.arange(3, 7)), np.log(e1), 1)[0]
    s2 = np.polyfit(np.log(0.5 ** np.arange(3, 7)), np.log(e2), 1)[0]
    c.ok("S7 |CV1-CV| slope ~ 2", abs(s1 - 2) < 0.2, "%.3f" % s1)
    c.ok("S7 |CV2-CV| slope ~ 3", abs(s2 - 3) < 0.2, "%.3f" % s2)
    c.ok("S7 CV <= CV1 (Laspeyres bound)",
         bool(np.all(hq["cv"] <= hq["cv1"] + 1e-12)))

    # S8 Hand-checkable second order, one household, n=2, AIDS with
    # G12 = g: Ec = [[ -..]] checked against a direct analytic expression.
    #   CD-like with G: w1 = a1 + g(p1-p2) + b1 L. Take beta=0 so u-shift
    #   is irrelevant: ln e = a(p) + u, so e(p1)/x = exp(a(p1)-a(p0)).
    #   ln x = 1 (ln x = a(p0) = 0 would be the L = 0 blow-up flag).
    g = 0.04
    m2 = Model(np.array([[0.6, 0.4]]), np.array([[g, -g], [-g, g]]),
               np.zeros(2), np.zeros(2), 0.0)
    Z2 = np.ones((1, 1))
    P02 = np.zeros((1, 2))
    P12 = np.array([[0.2, 0.0]])
    h2 = household_welfare(m2, Z2, P02, P12, np.array([1.0]))
    e1 = math.e
    cv_exact = e1 * (math.exp(0.6 * 0.2 + 0.5 * g * 0.04) - 1.0)
    r1 = math.expm1(0.2)
    # w=(0.6,0.4); Ec_11 = g/w1 - 1 + w1
    cv2_hand = e1 * (0.6 * r1 + 0.5 * 0.6 * (g / 0.6 - 1 + 0.6) * r1 * r1)
    c.ok("S8 hand CV (n=2, beta=0)", relerr(h2["cv"], cv_exact) < 1e-14,
         "%.2e" % relerr(h2["cv"], cv_exact))
    c.ok("S8 hand CV1", relerr(h2["cv1"], e1 * 0.6 * r1) < 1e-14)
    c.ok("S8 hand CV2", relerr(h2["cv2"], cv2_hand) < 1e-14,
         "%.2e" % relerr(h2["cv2"], cv2_hand))

    # S9 Weighted quantile groups, hand cases.
    grp, cuts = weighted_quantile_groups(np.arange(1, 11), np.ones(10), 5)
    c.ok("S9 equal weights 10 obs k=5",
         grp.tolist() == [1, 1, 2, 2, 3, 3, 4, 4, 5, 5], str(grp.tolist()))
    # ties at cut stay low: y=[1,2,2,2,3,4], k=2 -> F(2)=4/6>=.5, cut=2.
    grp, cuts = weighted_quantile_groups(np.array([4, 2, 1, 2, 3, 2.]),
                                         np.ones(6), 2)
    c.ok("S9 ties at cut stay in lower group",
         grp.tolist() == [2, 1, 1, 1, 2, 1], str(grp.tolist()))
    # weights: y=1..4, s=(3,1,1,3), k=2 -> F=(3/8,4/8,..) cut=2.
    grp, _ = weighted_quantile_groups(np.array([1., 2, 3, 4]),
                                      np.array([3., 1, 1, 3]), 2)
    c.ok("S9 weighted cut", grp.tolist() == [1, 1, 2, 2], str(grp.tolist()))
    # weights: y=1..4, s=(1,1,1,5), k=2 -> F=(1/8,2/8,3/8,1) cut=4.
    grp, _ = weighted_quantile_groups(np.array([1., 2, 3, 4]),
                                      np.array([1., 1, 1, 5]), 2)
    c.ok("S9 heavy top weight", grp.tolist() == [1, 1, 1, 1],
         str(grp.tolist()))

    # S10 Design variance, hand computed.
    # Stratum A: 2 PSUs, PSU totals 1 and 3, f=0.5:
    #   (1-0.5) * 2/1 * ((1-2)^2 + (3-2)^2) = 2
    # Stratum B: 3 PSUs, totals 2, 4, 6, no FPC (fpc given as 0):
    #   1 * 3/2 * (4 + 0 + 4) = 12.          V = 14.
    strata = np.array(["A", "A", "A", "B", "B", "B", "B"])
    psu = np.array([1, 1, 2, 1, 2, 3, 3])
    fpc = np.array([0.5, 0.5, 0.5, 0, 0, 0, 0.])
    yv = np.array([0.25, 0.75, 3.0, 2.0, 4.0, 1.0, 5.0])
    D = Design(strata, psu, fpc)
    c.ok("S10 stratified cluster V = 14", abs(D.variance(yv) - 14) < 1e-12,
         "%.15g" % D.variance(yv))
    # fpc as PSU population counts: A has N=4 PSUs -> f=0.5; B N=6 -> f=.5
    D2 = Design(strata, psu, np.array([4, 4, 4, 6, 6, 6, 6.]))
    c.ok("S10 fpc as population count", abs(D2.variance(yv) - 8) < 1e-12,
         "%.15g" % D2.variance(yv))
    # census: f=1 -> V=0 (K4)
    D3 = Design(strata, psu, np.ones(7))
    c.ok("S10 census FPC=1 gives 0", D3.variance(yv) == 0.0)
    # singleton handling
    st1 = np.array(["A", "A", "B"])
    ps1 = np.array([1, 2, 1])
    try:
        Design(st1, ps1)
        c.ok("S10 singleton error default", False)
    except ValueError:
        c.ok("S10 singleton error default", True)
    yz = np.array([1.0, 3.0, 5.0])
    c.ok("S10 singleton certainty",
         abs(Design(st1, ps1, singleton="certainty").variance(yz) - 4) < 1e-12)
    # centered: zbar_all = 3; A: 2/1*(1+1)=4; B: (5-3)^2 = 4 -> 8
    c.ok("S10 singleton centered",
         abs(Design(st1, ps1, singleton="centered").variance(yz) - 8) < 1e-12)

    # S11 Aggregation identities (I3) and hand ratio SE.
    H = 6
    yv = np.array([1., 2, 3, 4, 5, 6])
    xv = np.array([10., 10, 20, 20, 40, 40])
    sv = np.array([1., 2, 1, 2, 1, 2])
    gv = np.array([1, 1, 2, 2, 2, 1])
    valid = np.ones(H, bool)
    Ds = Design(np.zeros(H, int), np.arange(H))
    agg = aggregate(yv, xv, sv, valid, gv, Ds)
    tot = agg["1"]["total"] + agg["2"]["total"]
    c.ok("S11 group totals sum to overall",
         abs(tot - agg["overall"]["total"]) < 1e-12)
    c.ok("S11 shares sum to 1",
         abs(agg["1"]["share"] + agg["2"]["share"] - 1) < 1e-15)
    c.ok("S11 overall ratio = T/X", abs(agg["overall"]["ratio"]
                                         - np.sum(sv * yv) / np.sum(sv * xv))
         < 1e-15)
    # SRSWR one-stage, total SE: n/(n-1) sum (s y - mean)^2
    t = sv * yv
    hand = math.sqrt(H / (H - 1) * np.sum((t - t.mean()) ** 2))
    c.ok("S11 overall total SE (with-replacement formula)",
         abs(agg["overall"]["se_total"] - hand) < 1e-12)
    # Scaling weights by 3 scales totals/SEs by 3, leaves ratios/means.
    agg3 = aggregate(yv, xv, 3 * sv, valid, gv, Ds)
    c.ok("S11 weight scaling", abs(agg3["2"]["total"] - 3 * agg["2"]["total"])
         < 1e-12 and abs(agg3["2"]["ratio"] - agg["2"]["ratio"]) < 1e-15
         and abs(agg3["2"]["se_ratio"] - agg["2"]["se_ratio"]) < 1e-15)
    # Domain ratio SE vs numerical delta method on PSU totals:
    # R = sum_c Y_c / sum_c X_c (domain), Var by delta = n/(n-1) sum (zc-zbar)^2
    d2 = (gv == 2).astype(float)
    Yc, Xc = sv * d2 * yv, sv * d2 * xv
    R = Yc.sum() / Xc.sum()
    zc = (Yc - R * Xc) / Xc.sum()
    hand = math.sqrt(H / (H - 1) * np.sum((zc - zc.mean()) ** 2))
    c.ok("S11 domain ratio SE", abs(agg["2"]["se_ratio"] - hand) < 1e-14)
    # Invalid exclusion: invalidate household 0, its weight share in grp 1.
    v2 = valid.copy()
    v2[0] = False
    aggi = aggregate(yv, xv, sv, v2, gv, Ds)
    c.ok("S11 excluded weight share",
         abs(aggi["1"]["excluded_weight_share"] - 1.0 / 5.0) < 1e-15)
    c.ok("S11 excluded total", abs(aggi["1"]["total"]
                                   - (agg["1"]["total"] - 1.0)) < 1e-12)

    # S12 Linearized ratio SE vs jackknife-free numerical check: perturb
    # PSU totals, the delta-method gradient equals the linearized score.
    # (Exact analytic identity: d R / d Y_c = 1/X, d R / d X_c = -R/X.)
    # Covered by S11 hand formula; here check mean = ratio with x=1.
    aggm = aggregate(yv, np.ones(H), sv, valid, gv, Ds)
    c.ok("S12 mean = ratio with x = 1 (value and SE)",
         abs(aggm["2"]["mean"] - aggm["2"]["ratio"]) < 1e-15
         and abs(aggm["2"]["se_mean"] - aggm["2"]["se_ratio"]) < 1e-15)

    print("ALL %d CHECKS PASSED" % c.n if c.nfail == 0
          else "%d CHECKS FAILED" % c.nfail)
    return c.nfail == 0


# ---------------------------------------------------------------------------
# Fixture I/O (format: README.md). Adapted to the D-C4.3 fixture export.
# ---------------------------------------------------------------------------

def read_csv(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise ValueError("empty CSV: " + path)
    return rows


def col(rows, name, typ=float):
    return np.array([typ(r[name]) for r in rows])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--fixture-dir")
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.self_test:
        sys.exit(0 if self_test() else 1)
    if not args.fixture_dir:
        ap.error("--self-test or --fixture-dir required")
    from_fixture(args.fixture_dir, args.out or args.fixture_dir)


def fmt(v):
    """Shortest round-trip text; empty for not applicable / missing."""
    if v is None:
        return ""
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    v = float(v)
    return "" if not math.isfinite(v) else repr(v)


def load_fixture(fdir):
    cfg = {r["key"]: r["value"] for r in read_csv(
        os.path.join(fdir, "scenario_config.csv"))}
    n = int(cfg["n"])
    nint = int(cfg["nint"])
    alpha0 = float(cfg["alpha0"])
    k = int(cfg["k_groups"])
    prow = read_csv(os.path.join(fdir, "scenario_params.csv"))
    models = {}
    for name in sorted(set(r["model"] for r in prow)):
        rows = sorted((r for r in prow if r["model"] == name),
                      key=lambda r: int(r["row"]))
        B = np.array([[float(r["g%d" % (j + 1)]) for j in range(n)]
                      for r in rows])
        labels = [r["label"] for r in rows]
        # layout: const | z1..zK | gamma1..gamman | beta | [lambda]
        A = B[:1 + nint]
        G = B[1 + nint:1 + nint + n]      # row j = gamma_j (equation cols)
        G = G.T                           # G[i, j] = gamma_ij, eq i, price j
        beta = B[1 + nint + n]
        lam = B[2 + nint + n] if len(rows) > 2 + nint + n else np.zeros(n)
        assert labels[1 + nint + n] == "beta"
        # Restrictions stated by the fixture, verified here, not assumed.
        assert abs(A[0].sum() - 1) < 1e-12 and np.all(abs(A[1:].sum(1)) < 1e-12)
        assert np.all(abs(G.sum(0)) < 1e-12) and np.all(abs(G.sum(1)) < 1e-12)
        assert np.max(abs(G - G.T)) == 0.0
        assert abs(beta.sum()) < 1e-12 and abs(lam.sum()) < 1e-12
        models[name] = Model(A, G, beta, lam, alpha0)
    hrows = read_csv(os.path.join(fdir, "scenario_households.csv"))
    hh = dict(
        hh_id=col(hrows, "hh_id", int),
        stratum=col(hrows, "stratum", int),
        psu=col(hrows, "psu", int),
        fpc=col(hrows, "fpc"),
        s=col(hrows, "weight"),
        Z=np.column_stack([np.ones(len(hrows))]
                          + [col(hrows, "z%d" % (j + 1)) for j in range(nint)]),
        P0=np.column_stack([col(hrows, "lnp%d" % (j + 1)) for j in range(n)]),
        lnx=col(hrows, "lnx"),
        D5=np.column_stack([col(hrows, "d5_%d" % (j + 1)) for j in range(n)]),
    )
    srows = read_csv(os.path.join(fdir, "scenario_spec.csv"))
    specs = {}
    for name in sorted(set(r["scenario"] for r in srows)):
        rows = sorted((r for r in srows if r["scenario"] == name),
                      key=lambda r: int(r["good"]))
        kinds = set(r["kind"] for r in rows)
        assert len(kinds) == 1 and len(rows) == n
        sp = {key: np.array([float(r[key]) for r in rows])
              for key in ("dlnp", "t0", "t1", "tau0", "tau1", "rho")}
        sp["kind"] = kinds.pop()
        specs[name] = sp
    return models, hh, specs, k


def scenario_prices(sp, P0, D5):
    """Design section 3.2 / fixture README table."""
    kind = sp["kind"]
    if kind == "price":
        return P0 + sp["dlnp"][None, :]
    if kind == "price_hh":
        return P0 + D5
    if kind == "advalorem":
        assert np.all(sp["t0"] > -1) and np.all(sp["t1"] > -1)
        return P0 + sp["rho"] * (np.log1p(sp["t1"]) - np.log1p(sp["t0"]))
    if kind == "specific":
        lev = np.exp(P0) + sp["rho"] * (sp["tau1"] - sp["tau0"])
        assert np.all(lev > 0)
        return np.log(lev)
    raise ValueError("unknown scenario kind " + kind)


def revenue(m, sp, Z, P0, P1, lnx):
    """Change in tax paid at Marshallian demand, nominal x fixed (design
    section 3.2; Deaton-Muellbauer 1980 excess-burden accounting)."""
    kind = sp["kind"]
    x = np.exp(lnx)
    w0 = m.shares(Z, P0, lnx)
    w1 = m.shares(Z, P1, lnx)
    if kind == "advalorem":
        t0, t1 = sp["t0"], sp["t1"]
        return x * np.sum(t1 / (1 + t1) * w1 - t0 / (1 + t0) * w0, axis=1)
    if kind == "specific":
        return x * np.sum(sp["tau1"] * w1 / np.exp(P1)
                          - sp["tau0"] * w0 / np.exp(P0), axis=1)
    return None


def from_fixture(fdir, outdir):
    models, hh, specs, k = load_fixture(fdir)
    s, lnx, Z, P0 = hh["s"], hh["lnx"], hh["Z"], hh["P0"]
    x = np.exp(lnx)
    groups, cuts = weighted_quantile_groups(lnx, s, k)
    design = Design(hh["stratum"], hh["psu"], hh["fpc"])
    hh_lines = ["model,scenario,hh_id,group,cv,ev,cv1,cv2,revenue,"
                "excessburden"]
    g_lines = ["model,scenario,group,measure,stat,value,se_design"]
    summary = []
    checks = []
    glabels = [0] + list(range(1, k + 1))
    N0 = s.sum()
    for mname in sorted(models):
        m = models[mname]
        for sname in sorted(specs):
            sp = specs[sname]
            P1 = scenario_prices(sp, P0, hh["D5"])
            w = household_welfare(m, Z, P0, P1, lnx)
            if not np.all(w["valid"]):
                raise SystemExit("%s %s: %d invalid households (flags: "
                                 "blowup %d, nonfinite %d, share %d)" % (
                                     mname, sname, int((~w["valid"]).sum()),
                                     w["flag_blowup"].sum(),
                                     w["flag_nonfinite"].sum(),
                                     w["flag_share"].sum()))
            # Independent routes on the real fixture (every 50th household):
            # Shephard path integral for CV, root finding for EV (K2, K3).
            sub = np.arange(0, len(lnx), 50)
            cvpi = np.array([cv_by_path_integral(m, Z[i], P0[i], P1[i],
                                                 lnx[i]) for i in sub])
            evr = np.array([x[i] - math.exp(lne_by_root(
                m, Z[i], P0[i], w["u1"][i], lnx[i])) for i in sub])
            e_cv = relerr(w["cv"][sub], cvpi)
            e_ev = relerr(w["ev"][sub], evr)
            if not (e_cv < 1e-10 and e_ev < 1e-10):
                raise SystemExit("%s %s: independent route mismatch cv %.2e "
                                 "ev %.2e" % (mname, sname, e_cv, e_ev))
            # Laspeyres bound CV <= CV1 holds where e(p,u0) is concave in
            # price levels, i.e. where the Slutsky matrix diag(w0) Ec is
            # negative semi-definite at the base point (design I4).
            Ec, w0 = m.comp_elas(Z, P0, lnx)
            Sl = w0[:, :, None] * Ec
            Sl = 0.5 * (Sl + np.transpose(Sl, (0, 2, 1)))
            nsd = np.max(np.linalg.eigvalsh(Sl), axis=1) <= 1e-12
            above = w["cv"] > w["cv1"] + 1e-12 * x
            if np.any(above & nsd):
                raise SystemExit("%s %s: CV > CV1 at a concave household"
                                 % (mname, sname))
            checks.append("%s %s: path-integral CV max rel err %.1e, "
                          "root-finding EV %.1e (%d households); Slutsky "
                          "not NSD at %d households, CV > CV1 at %d (all "
                          "among them)" % (mname, sname, e_cv, e_ev,
                                           sub.size, int((~nsd).sum()),
                                           int(above.sum())))
            R = revenue(m, sp, Z, P0, P1, lnx)
            vals = {k2: w[k2] for k2 in MEASURES}
            if R is not None:
                vals["revenue"] = R
                vals["excessburden"] = w["cv"] - R
            for i in range(len(lnx)):
                hh_lines.append(",".join([
                    mname, sname, str(hh["hh_id"][i]), str(groups[i])]
                    + [fmt(vals[c][i]) if c in vals else ""
                       for c in ("cv", "ev", "cv1", "cv2", "revenue",
                                 "excessburden")]))
            # Group-level design counts (measure "none").
            for g in glabels:
                d = np.ones_like(s) if g == 0 else (groups == g) * 1.0
                for st, v in (("nsample", int(d.sum())),
                              ("popweight", (s * d).sum()),
                              ("weightshare", (s * d).sum() / N0)):
                    g_lines.append(",".join([mname, sname, str(g), "none",
                                             st, fmt(v), ""]))
            for meas in ("cv", "ev", "cv1", "cv2", "revenue",
                         "excessburden"):
                if meas not in vals:
                    continue
                agg = aggregate(vals[meas], x, s, w["valid"], groups,
                                design if meas in ("cv", "ev") else None)
                # I3 identities on the fixture.
                tg = sum(agg[str(g)]["total"] for g in range(1, k + 1))
                sg = sum(agg[str(g)]["share"] for g in range(1, k + 1))
                if not (abs(tg - agg["overall"]["total"])
                        <= 1e-12 * abs(agg["overall"]["total"])
                        and abs(sg - 1) < 1e-12):
                    raise SystemExit("aggregation identity failed")
                for g in glabels:
                    r = agg["overall" if g == 0 else str(g)]
                    for st, key in (("total", "total"), ("mean", "mean"),
                                    ("ratio", "ratio"),
                                    ("meanratio", "meanratio"),
                                    ("lossshare", "share")):
                        se = r.get("se_" + key)
                        g_lines.append(",".join([mname, sname, str(g), meas,
                                                 st, fmt(r[key]), fmt(se)]))
                if meas in ("cv", "ev", "cv1", "cv2"):
                    a0 = agg["overall"]
                    summary.append((mname, sname, meas, a0["total"],
                                    a0.get("se_total"), a0["ratio"],
                                    a0.get("se_ratio"), agg["1"]["ratio"],
                                    agg[str(k)]["ratio"]))
    with open(os.path.join(outdir, "scenario_reference_households.csv"),
              "w", newline="") as fh:
        fh.write("\n".join(hh_lines) + "\n")
    with open(os.path.join(outdir, "scenario_reference_groups.csv"),
              "w", newline="") as fh:
        fh.write("\n".join(g_lines) + "\n")
    wshare = [float(s[groups == g].sum() / N0) for g in range(1, k + 1)]
    lines = ["# independent-route checks on the fixture:"]
    lines += ["#   " + c for c in checks]
    lines += ["# group sizes: " + " ".join(str(int((groups == g).sum()))
                                         for g in range(1, k + 1)),
              "# group weight shares: " + " ".join("%.4f" % v
                                                 for v in wshare)]
    lines += ["# scenario_reference.py summary (overall total, ratio of totals "
             "to expenditure; decile 1 and decile %d ratio)" % k,
             "# decile cut points on lnx: " + " ".join(fmt(c) for c in cuts),
             "model scenario measure total se_total ratio se_ratio "
             "ratio_d1 ratio_d%d" % k]
    for t in summary:
        lines.append(" ".join([t[0], t[1], t[2]]
                              + ["%.10g" % v if v is not None else "-"
                                 for v in t[3:]]))
    with open(os.path.join(outdir, "scenario_reference_summary.txt"),
              "w", newline="") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print("wrote %d household rows, %d group rows to %s"
          % (len(hh_lines) - 1, len(g_lines) - 1, outdir))


if __name__ == "__main__":
    main()
