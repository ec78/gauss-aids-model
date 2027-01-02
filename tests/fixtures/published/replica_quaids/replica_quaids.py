"""Independent Python replica of QUAIDS / AIDS on Stata food.dta (roadmap E3).

Written from the published model equations only:
  * Poi (2002), Stata Journal 2(4): 403-410, eq. (1)-(8): QUAIDS share
    equations, translog price index, b(p), adding-up / homogeneity /
    symmetry restrictions, concentrated Gaussian log likelihood for K-1
    equations.
  * Poi (2008), Stata Journal 8(4): 554-556, and Stata [R] nlsur (methods
    and formulas): iterated feasible GNLS, equal to ML at convergence.
It does NOT use, read or port this repository's GAUSS code in src/.

Author: the Claude agent that ran roadmap stage E3 (see README.md). The
D-C1 implementer must be a different agent.

Run (from the repository root or anywhere; Python 3.12, numpy, scipy,
pandas):
    python -I tests/fixtures/published/replica_quaids/replica_quaids.py
Writes replica_output.json next to this script and prints a comparison
with ../poi_quaids/poi_published_targets.json.
"""

import hashlib
import json
import os
import platform
import sys

import numpy as np
import pandas as pd
import scipy
from scipy import linalg

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "poi_food", "food.dta")
TARGETS = os.path.join(HERE, "..", "poi_quaids", "poi_published_targets.json")
OUT = os.path.join(HERE, "replica_output.json")
DATA_SHA256 = "fa393d6c90c9468a344434a1ce7edadf39dd238923fc29231726beb0d684e6e4"
K = 4
ALPHA0 = 5.0


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


# --------------------------------------------------------------------------
# Parameterisation.  Free parameters theta follow Poi (2008)'s nlsur order:
#   a1 a2 a3, b1 b2 b3, g11 g12 g13 g22 g23 g33, [l1 l2 l3]
# Full parameters phi = c + T theta:
#   phi = [alpha(4), beta(4), vec(Gamma) (16, row-major), lambda(4)]
# with alpha4 = 1 - sum, beta4 = -sum, lambda4 = -sum (adding-up),
# Gamma symmetric with every row summing to zero (homogeneity + symmetry;
# adding-up then follows).
# --------------------------------------------------------------------------
def free_names(quadratic):
    names = ["a1", "a2", "a3", "b1", "b2", "b3",
             "g11", "g12", "g13", "g22", "g23", "g33"]
    if quadratic:
        names += ["l1", "l2", "l3"]
    return names


def full_map(quadratic):
    nfree = 15 if quadratic else 12
    nphi = 4 + 4 + 16 + 4
    c = np.zeros(nphi)
    T = np.zeros((nphi, nfree))
    # alpha
    for i in range(3):
        T[i, i] = 1.0
        T[3, i] = -1.0
    c[3] = 1.0
    # beta
    for i in range(3):
        T[4 + i, 3 + i] = 1.0
        T[7, 3 + i] = -1.0
    # Gamma: free upper triangle of the leading 3x3 block
    idx = {(0, 0): 6, (0, 1): 7, (0, 2): 8, (1, 1): 9, (1, 2): 10, (2, 2): 11}
    G = np.zeros((4, 4, nfree))
    for (i, j), k in idx.items():
        G[i, j, k] = 1.0
        G[j, i, k] = 1.0
    for i in range(3):
        G[i, 3, :] = -G[i, :3, :].sum(axis=0)
        G[3, i, :] = G[i, 3, :]
    G[3, 3, :] = -G[3, :3, :].sum(axis=0)
    T[8:24, :] = G.reshape(16, nfree)
    # lambda
    if quadratic:
        for i in range(3):
            T[24 + i, 12 + i] = 1.0
            T[27, 12 + i] = -1.0
    return c, T


def unpack(phi):
    return phi[0:4], phi[4:8], phi[8:24].reshape(4, 4), phi[24:28]


def predict(phi, lnp, lnm, jac=False):
    """Predicted shares (N x K) and optionally d w / d phi (N x K x 28)."""
    a, b, G, lam = unpack(phi)
    lnP = ALPHA0 + lnp @ a + 0.5 * np.einsum("ti,ij,tj->t", lnp, G, lnp)
    lnb = lnp @ b
    r = lnm - lnP
    eb = np.exp(-lnb)
    w = a[None, :] + lnp @ G.T + np.outer(r, b) + np.outer(eb * r * r, lam)
    if not jac:
        return w
    N = lnp.shape[0]
    J = np.zeros((N, K, 28))
    # derivatives of lnP and lnb with respect to phi
    dlnP = np.zeros((N, 28))
    dlnP[:, 0:4] = lnp
    dlnP[:, 8:24] = 0.5 * np.einsum("ti,tj->tij", lnp, lnp).reshape(N, 16)
    dlnb = np.zeros((N, 28))
    dlnb[:, 4:8] = lnp
    for i in range(K):
        J[:, i, i] = 1.0                      # alpha_i
        J[:, i, 4 + i] = r                    # beta_i
        J[:, i, 8 + 4 * i:8 + 4 * i + 4] = lnp  # Gamma_i.
        J[:, i, 24 + i] = eb * r * r          # lambda_i
        cr = b[i] + 2.0 * lam[i] * eb * r     # d w_i / d r
        cb = -lam[i] * eb * r * r             # d w_i / d lnb
        J[:, i, :] += -cr[:, None] * dlnP + cb[:, None] * dlnb
    return w, J


class Model:
    def __init__(self, W, lnp, lnm, quadratic):
        self.W = W[:, :K - 1]
        self.lnp, self.lnm = lnp, lnm
        self.quadratic = quadratic
        self.c, self.T = full_map(quadratic)
        self.N = W.shape[0]

    def phi(self, theta):
        return self.c + self.T @ theta

    def resid(self, theta, jac=False):
        if jac:
            w, J = predict(self.phi(theta), self.lnp, self.lnm, jac=True)
            Jt = np.einsum("tip,pk->tik", J[:, :K - 1, :], self.T)
            return self.W - w[:, :K - 1], Jt   # d e / d theta = -Jt
        return self.W - predict(self.phi(theta), self.lnp, self.lnm)[:, :K - 1]

    def loglik(self, theta):
        e = self.resid(theta)
        S = e.T @ e / self.N
        m = K - 1
        return -self.N / 2.0 * (m * (1.0 + np.log(2.0 * np.pi))
                                + np.linalg.slogdet(S)[1])

    def score(self, theta):
        """Analytic gradient of the concentrated log likelihood."""
        e, J = self.resid(theta, jac=True)
        S = e.T @ e / self.N
        Si = np.linalg.inv(S)
        return np.einsum("ti,ij,tjk->k", e, Si, J)

    def gls_step_solve(self, theta, Si, tol=1e-14, maxit=200):
        """Minimise sum_t e_t' Si e_t over theta by Gauss-Newton with step
        halving (Sigma held fixed)."""
        def obj(th):
            e = self.resid(th)
            return np.einsum("ti,ij,tj->", e, Si, e)
        f = obj(theta)
        for _ in range(maxit):
            e, J = self.resid(theta, jac=True)
            A = np.einsum("tik,ij,tjl->kl", J, Si, J)
            g = np.einsum("tik,ij,tj->k", J, Si, e)
            step = linalg.solve(A, g, assume_a="pos")
            s = 1.0
            while True:
                th_new = theta + s * step
                f_new = obj(th_new)
                if f_new <= f or s < 1e-10:
                    break
                s *= 0.5
            theta, f_old, f = th_new, f, f_new
            if np.max(np.abs(s * step)) < tol or abs(f_old - f) <= 1e-15 * abs(f):
                break
        return theta

    def fit_ifgnls(self, theta0, tol=1e-13, maxit=500):
        m = K - 1
        theta = self.gls_step_solve(theta0, np.eye(m))   # NLS start
        history = []
        for it in range(maxit):
            e = self.resid(theta)
            S = e.T @ e / self.N
            theta_new = self.gls_step_solve(theta, np.linalg.inv(S))
            ch = np.max(np.abs(theta_new - theta))
            history.append(ch)
            theta = theta_new
            if ch < tol:
                break
        return theta, it + 1, history

    def vcov_gn(self, theta):
        """nlsur-style: inverse of sum_t J_t' Sigma^-1 J_t, Sigma = E'E/N."""
        e, J = self.resid(theta, jac=True)
        Si = np.linalg.inv(e.T @ e / self.N)
        return np.linalg.inv(np.einsum("tik,ij,tjl->kl", J, Si, J))

    def vcov_hessian(self, theta, h=1e-6):
        """ml-style: inverse of minus the Hessian of the concentrated log
        likelihood, Hessian by central differences of the analytic score."""
        p = theta.size
        H = np.zeros((p, p))
        for k in range(p):
            d = np.zeros(p)
            d[k] = h
            H[:, k] = (self.score(theta + d) - self.score(theta - d)) / (2 * h)
        H = 0.5 * (H + H.T)
        return np.linalg.inv(-H)


def check_jacobian(model, theta):
    """Finite-difference check of the analytic Jacobian (self-test)."""
    e0, J = model.resid(theta, jac=True)
    err = 0.0
    for k in range(theta.size):
        d = np.zeros(theta.size)
        d[k] = 1e-6
        num = -(model.resid(theta + d) - model.resid(theta - d)) / 2e-6
        err = max(err, np.max(np.abs(num - J[:, :, k])))
    return err


def full_table(model, theta, V):
    phi = model.phi(theta)
    Vphi = model.T @ V @ model.T.T
    se = np.sqrt(np.clip(np.diag(Vphi), 0, None))
    out = {}
    for i in range(K):
        out[f"alpha{i+1}"] = [phi[i], se[i]]
    for i in range(K):
        out[f"beta{i+1}"] = [phi[4 + i], se[4 + i]]
    for j in range(K):          # Poi (2002) naming: gamma<row><col>, row >= col
        for i in range(j, K):
            k = 8 + 4 * i + j
            out[f"gamma{i+1}{j+1}"] = [phi[k], se[k]]
    if model.quadratic:
        for i in range(K):
            out[f"lambda{i+1}"] = [phi[24 + i], se[24 + i]]
    return out


def wald_lambda(theta, V):
    l = theta[12:15]
    Vl = V[12:15, 12:15]
    chi2 = float(l @ np.linalg.solve(Vl, l))
    from scipy.stats import chi2 as c2
    return {"chi2": chi2, "df": 3, "p": float(c2.sf(chi2, 3))}


def eq_stats(model, theta):
    e = model.resid(theta)
    out = {}
    for i in range(K - 1):
        rss = float(e[:, i] @ e[:, i])
        out[f"w{i+1}"] = {"rmse": np.sqrt(rss / model.N),
                          "uncentered_r2": 1.0 - rss / float(model.W[:, i] @ model.W[:, i])}
    return out


def compare(rep, pub):
    """Max abs differences for point estimates and SEs present in both."""
    dc, ds, worst_c, worst_s = 0.0, 0.0, None, None
    for k, (v, s) in pub.items():
        a = abs(rep[k][0] - v)
        b = abs(rep[k][1] - s)
        if a > dc:
            dc, worst_c = a, k
        if b > ds:
            ds, worst_s = b, k
    return {"n_params": len(pub), "max_abs_diff_coef": dc, "worst_coef": worst_c,
            "max_abs_diff_se": ds, "worst_se": worst_s}


def main():
    got = sha256(DATA)
    if got != DATA_SHA256:
        sys.exit(f"food.dta sha256 mismatch: {got}")
    d = pd.read_stata(DATA)
    # Use the stored w, lnp, lnexp exactly as Poi does (float storage,
    # promoted exactly to double).
    W = d[["w1", "w2", "w3", "w4"]].to_numpy(dtype=np.float64)
    lnp = d[["lnp1", "lnp2", "lnp3", "lnp4"]].to_numpy(dtype=np.float64)
    lnm = d["lnexp"].to_numpy(dtype=np.float64)
    N = W.shape[0]

    results = {}
    targets = json.load(open(TARGETS, encoding="utf-8"))["tables"]
    for label, quad in (("quaids", True), ("aids", False)):
        model = Model(W, lnp, lnm, quad)
        theta0 = np.zeros(15 if quad else 12)
        theta0[:3] = W[:, :3].mean(axis=0)
        theta, nit, hist = model.fit_ifgnls(theta0)
        jac_err = check_jacobian(model, theta)
        score = model.score(theta)
        Vgn = model.vcov_gn(theta)
        Vh = model.vcov_hessian(theta)
        res = {
            "model": label.upper(),
            "alpha0": ALPHA0,
            "free_parameters": dict(zip(free_names(quad), theta.tolist())),
            "log_likelihood": model.loglik(theta),
            "ifgnls_outer_iterations": nit,
            "final_param_change": hist[-1],
            "max_abs_score_at_solution": float(np.max(np.abs(score))),
            "jacobian_fd_check_max_abs_err": jac_err,
            "table_se_gn": full_table(model, theta, Vgn),
            "table_se_hessian": full_table(model, theta, Vh),
            "equation_stats": eq_stats(model, theta),
        }
        if quad:
            res["wald_lambda_all_zero_hessian"] = wald_lambda(theta, Vh)
        results[label] = res

    comp = {
        "poi2002_quaids_ml (vs Hessian SEs)": dict(
            compare(results["quaids"]["table_se_hessian"],
                    targets["poi2002_quaids_ml"]["coef"]),
            loglik_abs_diff=abs(results["quaids"]["log_likelihood"]
                                - targets["poi2002_quaids_ml"]["log_likelihood"])),
        "poi2008_quaids_nlsur_ifgnls (vs GN SEs)": compare(
            results["quaids"]["table_se_gn"],
            targets["poi2008_quaids_nlsur_ifgnls"]["coef"]),
        "stata_nlsur_example5_aids_ifgnls (vs GN SEs)": compare(
            results["aids"]["table_se_gn"],
            targets["stata_nlsur_example5_aids_ifgnls"]["coef"]),
    }

    def eqdiff(rep, pub):
        # RMSE is printed to 7 significant digits, uncentered R-sq to 4
        # decimals; report the two separately.
        return {s: max(abs(rep[k][s] - v[s]) for k, v in pub.items())
                for s in ("rmse", "uncentered_r2")}
    comp["poi2008_equation_stats_max_abs_diff"] = eqdiff(
        results["quaids"]["equation_stats"],
        targets["poi2008_quaids_nlsur_ifgnls"]["equation_stats"])
    comp["nlsur_example5_equation_stats_max_abs_diff"] = eqdiff(
        results["aids"]["equation_stats"],
        targets["stata_nlsur_example5_aids_ifgnls"]["equation_stats"])
    comp["poi2002_wald_chi2_abs_diff"] = abs(
        results["quaids"]["wald_lambda_all_zero_hessian"]["chi2"]
        - targets["poi2002_quaids_ml"]["wald_lambda_all_zero"]["chi2"])

    out = {
        "generator": "tests/fixtures/published/replica_quaids/replica_quaids.py",
        "generator_sha256": sha256(os.path.abspath(__file__)),
        "author": "Claude agent (roadmap E3); independent of src/ (see README.md)",
        "data_sha256": got,
        "targets_sha256": sha256(TARGETS),
        "N": N,
        "versions": {"python": platform.python_version(), "numpy": np.__version__,
                     "scipy": scipy.__version__, "pandas": pd.__version__},
        "results": results,
        "comparison_with_published": comp,
    }
    with open(OUT, "w", encoding="utf-8", newline="\n") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print(json.dumps(comp, indent=2))
    for lab in ("quaids", "aids"):
        r = results[lab]
        print(lab, "logL", r["log_likelihood"], "iters", r["ifgnls_outer_iterations"],
              "score", r["max_abs_score_at_solution"], "jacerr", r["jacobian_fd_check_max_abs_err"])


if __name__ == "__main__":
    main()
