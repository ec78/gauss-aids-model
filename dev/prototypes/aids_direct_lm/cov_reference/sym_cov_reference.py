"""Implementer's numpy replica of the A1 covariance protocol, sections 3, 4 and 7.2.

A SECOND CHECK, not the protocol's different-agent replica (section 12, P2
test 1): that one is independent/p2_independent_replica.py, written by the
P2 reviewer (see README.md). This file was written by the P2 implementer
(the author of quaidsdirectcov.src), from
dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md, not from the GAUSS code. It shares only the INPUT with GAUSS,
fixed to GAUSS output as protocol v2 section 12 (P2) requires: the data, the
MVP's symmetric estimate bRaw and u-hat = mOut.u, exported at %.17g by
export_cov_inputs.e. Everything else is recomputed here in its own way:

  * own parametrization phi (per equation: intercept rows, beta, rho; then
    the upper triangle of the symmetric (n-1)x(n-1) gamma block), not the
    GAUSS idx map; the sandwich is reparameterization invariant, so the
    reported V_full = F V F' must agree;
  * ANALYTIC residual Jacobian (GAUSS uses central differences);
  * SW (HC and CR) written out in its explicit stacked-GMM form,
    c G^-1 S G^-T / T^2 with G = d mean[g; h] / d(phi, pi)' taken by central
    differences of the stacked moments (no A, C or Q), and asserted equal
    to the influence-function form of protocol 3.4 (1e-6) before writing;
  * Z built here; pi-hat by numpy least squares, used only as the point
    at which u(pi) = u-hat - Z (pi - pi-hat) is differenced (and to check
    that the exported u-hat is the first-stage residual of these data);
  * elasticity gradient by central differences (GAUSS: analytic).

Outputs cov_python_<name>.csv (numeric, header kind,method,i,j,value):
  kind 1: V_full upper triangle (i <= j), vec(bFull) column-major indices
  kind 2: elasticity vector tau (method 0), eta | vec(eps') | vec(epsc')
  kind 3: elasticity SE per method
  kind 4: V_full of the elasticities is not written (SEs + the V_full check
          cover it; the gradient is checked separately in GAUSS)
Methods: 1 SW_HC, 2 SW_CR, 3 NV_HC, 4 NV_CR, 5 IG, 6 H1_HC1, 7 H1_CR1.

Usage (from this directory or anywhere):
    python -I sym_cov_reference.py            # writes both datasets
"""

import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATASETS = ("blanciforti", "d01s5")
LNX0 = 1.0  # protocol 7.2: ln x at P0 = mu = 1


def read_csv(path):
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh))
    return rows[0], np.array([[float(v) for v in r] for r in rows[1:]])


class Model:
    """AIDS, homogeneity by relative prices (good n is the reference),
    adding-up by dropping equation n, symmetry by a shared gamma entry."""

    def __init__(self, w, p, x, zinst, d, cluster, uhat):
        self.T, self.n = w.shape
        self.n1 = self.n - 1
        self.w = w[:, : self.n1]
        self.p = p
        self.x = x
        self.D = np.ones((self.T, 1)) if d is None else np.column_stack([np.ones(self.T), d])
        self.nI = self.D.shape[1]
        self.ng = self.nI + self.n1 + 2
        self.r = p[:, : self.n1] - p[:, [self.n1]]  # relative log prices
        self.cluster = cluster
        # first stage: x on [D, relative prices, p_n, instrument]
        self.Z = np.column_stack([self.D, self.r, p[:, self.n1], zinst])
        self.pi, *_ = np.linalg.lstsq(self.Z, x, rcond=None)
        assert np.abs(x - self.Z @ self.pi - uhat).max() <= 1e-10, "u-hat is not the first-stage residual"
        self.u = uhat
        # phi layout
        n1, nI = self.n1, self.nI
        self.per_eq = nI + 2
        self.tri = [(a, b) for a in range(n1) for b in range(a, n1)]
        self.k = n1 * self.per_eq + len(self.tri)

    # ---- phi <-> coefficient blocks ----
    def unpack(self, phi):
        n1, nI = self.n1, self.nI
        A = np.zeros((nI, n1))
        beta = np.zeros(n1)
        rho = np.zeros(n1)
        for i in range(n1):
            blk = phi[i * self.per_eq:(i + 1) * self.per_eq]
            A[:, i] = blk[:nI]
            beta[i] = blk[nI]
            rho[i] = blk[nI + 1]
        G = np.zeros((n1, n1))
        off = n1 * self.per_eq
        for m, (a, b) in enumerate(self.tri):
            G[a, b] = G[b, a] = phi[off + m]
        return A, G, beta, rho

    def from_braw(self, braw):
        n1, nI = self.n1, self.nI
        phi = np.zeros(self.k)
        for i in range(n1):
            phi[i * self.per_eq:i * self.per_eq + nI] = braw[:nI, i]
            phi[i * self.per_eq + nI] = braw[nI + n1, i]
            phi[i * self.per_eq + nI + 1] = braw[nI + n1 + 1, i]
        off = n1 * self.per_eq
        Gb = braw[nI:nI + n1, :]
        assert np.array_equal(Gb, Gb.T), "bRaw gamma block is not symmetric"
        for m, (a, b) in enumerate(self.tri):
            phi[off + m] = Gb[a, b]
        return phi

    def braw_projection(self):
        """P: phi = P vec(bRaw) (column-major, ng x n1), averaging gamma pairs."""
        n1, nI, ng = self.n1, self.nI, self.ng
        P = np.zeros((self.k, ng * n1))
        pos = lambda r, c: c * ng + r
        for i in range(n1):
            for j in range(nI):
                P[i * self.per_eq + j, pos(j, i)] = 1
            P[i * self.per_eq + nI, pos(nI + n1, i)] = 1
            P[i * self.per_eq + nI + 1, pos(nI + n1 + 1, i)] = 1
        off = n1 * self.per_eq
        for m, (a, b) in enumerate(self.tri):
            if a == b:
                P[off + m, pos(nI + a, a)] = 1
            else:
                P[off + m, pos(nI + a, b)] = 0.5
                P[off + m, pos(nI + b, a)] = 0.5
        return P

    def full(self, phi):
        """(ng+1) x n bFull: intercepts | gamma (n rows) | beta | rho."""
        A, G, beta, rho = self.unpack(phi)
        n, n1, nI = self.n, self.n1, self.nI
        B = np.zeros((nI + n + 2, n))
        B[:nI, :n1] = A
        B[nI:nI + n1, :n1] = G
        B[nI + n1, :n1] = -G.sum(axis=0)          # homogeneity: gamma_in
        B[nI + n, :n1] = beta
        B[nI + n + 1, :n1] = rho
        B[:, n1] = -B[:, :n1].sum(axis=1)         # adding-up
        B[0, n1] += 1.0
        return B

    # ---- model ----
    def fitted(self, phi, u=None):
        u = self.u if u is None else u
        A, G, beta, rho = self.unpack(phi)
        alpha_t = self.D @ A                       # T x n1
        P = self.p[:, self.n1] + (alpha_t * self.r).sum(1) + 0.5 * ((self.r @ G) * self.r).sum(1)
        lx = self.x - P
        f = alpha_t + self.r @ G + np.outer(lx, beta) + np.outer(u, rho)
        return f, lx

    def jac(self, phi):
        """J[t, i, k] = d f_{t,i} / d phi_k, analytic."""
        A, G, beta, rho = self.unpack(phi)
        _, lx = self.fitted(phi)
        T, n1, nI = self.T, self.n1, self.nI
        J = np.zeros((T, n1, self.k))
        dP = np.zeros((T, self.k))                 # d P_t / d phi
        for c in range(n1):
            for j in range(nI):
                dP[:, c * self.per_eq + j] = self.D[:, j] * self.r[:, c]
        off = n1 * self.per_eq
        for m, (a, b) in enumerate(self.tri):
            dP[:, off + m] = self.r[:, a] * self.r[:, b] if a != b else 0.5 * self.r[:, a] ** 2
        for i in range(n1):
            base = i * self.per_eq
            for j in range(nI):
                J[:, i, base + j] += self.D[:, j]
            J[:, i, base + nI] += lx
            J[:, i, base + nI + 1] += self.u
            for m, (a, b) in enumerate(self.tri):
                if a == i:
                    J[:, i, off + m] += self.r[:, b]
                if b == i and a != b:
                    J[:, i, off + m] += self.r[:, a]
            J[:, i, :] -= beta[i] * dP
        return J

    # ---- covariance pieces ----
    def outer_sum(self, psi, clustered):
        if not clustered:
            return psi.T @ psi, psi.shape[0]
        labels = np.unique(self.cluster)
        S = np.array([psi[self.cluster == g].sum(0) for g in labels])
        return S.T @ S, len(labels)

    def covariances(self, phi):
        T, ng = self.T, self.ng
        f, lx = self.fitted(phi)
        e = self.w - f
        Sig = e.T @ e / T
        Si = np.linalg.inv(Sig)
        _, _, _, rho = self.unpack(phi)
        J = self.jac(phi)
        g = np.einsum("tik,ij,tj->tk", J, Si, e)
        A = np.einsum("tik,ij,tjl->kl", J, Si, J) / T
        C = np.einsum("tik,ij,j,tm->km", J, Si, rho, self.Z) / T
        Q = self.Z.T @ self.Z / T
        h = self.Z * self.u[:, None]
        Ai = np.linalg.inv(A)
        psi_sw = (g + h @ np.linalg.solve(Q, C.T)) @ Ai
        psi_nv = g @ Ai
        cHC = T / (T - ng)
        out = {}
        for name, psi in (("SW", psi_sw), ("NV", psi_nv)):
            M, _ = self.outer_sum(psi, False)
            out[name + "_HC"] = cHC * M / T ** 2
            M, G = self.outer_sum(psi, True)
            cCR = G / (G - 1) * (T - 1) / (T - ng)
            out[name + "_CR"] = cCR * M / T ** 2
        out["IG"] = Ai / T
        # SW in its explicit stacked-GMM form (protocol 3.4: equal to the
        # influence form because the stacked system is exactly identified
        # and block triangular). Moments m_t(phi, pi) = [J_t' Si e_t; z_t u_t],
        # J and Si held at the estimate (3.2); G = d mean(m)/d(phi, pi)' by
        # central differences of the moments themselves (no A, C or Q used);
        # V = c G^-1 S G^-T / T^2, phi block. This is what is written out.
        par0 = np.concatenate([phi, self.pi])
        k, kz = self.k, self.Z.shape[1]

        def stacked(par):
            uu = self.u - self.Z @ (par[k:] - self.pi)
            ff, _ = self.fitted(par[:k], uu)
            ee = self.w - ff
            return np.column_stack([np.einsum("tik,ij,tj->tk", J, Si, ee),
                                    self.Z * uu[:, None]])

        Gm = np.zeros((k + kz, k + kz))
        for j in range(k + kz):
            hj = 1e-6 * max(1.0, abs(par0[j]))
            up = par0.copy(); up[j] += hj
            dn = par0.copy(); dn[j] -= hj
            Gm[:, j] = (stacked(up).mean(0) - stacked(dn).mean(0)) / (2 * hj)
        Gi = np.linalg.inv(Gm)
        m0 = stacked(par0)
        for tag, cl in (("SW_HC", False), ("SW_CR", True)):
            M, G = self.outer_sum(m0, cl)
            c = cHC if not cl else G / (G - 1) * (T - 1) / (T - ng)
            V = (c * Gi @ M @ Gi.T / T ** 2)[:k, :k]
            rel = np.abs(V - out[tag]).max() / np.abs(out[tag]).max()
            assert rel < 1e-6, "stacked-GMM and influence forms disagree (%s: %.3g)" % (tag, rel)
            self.stack_rel = max(getattr(self, "stack_rel", 0.0), rel)
            out[tag] = V
        # H1: 0.6.1 per-equation HC1/CR1 on X = [D, r, lx, u], symmetry not imposed
        X = np.column_stack([self.D, self.r, lx, self.u])
        k = X.shape[1]
        XXi = np.linalg.inv(X.T @ X)
        infl = np.column_stack([X * e[:, [i]] for i in range(self.n1)])
        bread = np.kron(np.eye(self.n1), XXi)
        Pm = self.braw_projection()
        for tag, cl in (("H1_HC1", False), ("H1_CR1", True)):
            M, G = self.outer_sum(infl, cl)
            c = G / (G - 1) * (T - 1) / (T - k)
            out[tag] = Pm @ (bread @ (c * M) @ bread) @ Pm.T
        return out

    def elasticities(self, phi):
        B = self.full(phi)
        n, nI = self.n, self.nI
        alpha = B[0, :]
        gam = B[nI:nI + n, :]          # gam[k, i]: price k in equation i
        beta = B[nI + n, :]
        wv = alpha + beta * LNX0
        eta = 1 + beta / wv
        eps = np.empty((n, n))
        for i in range(n):
            for j in range(n):
                eps[i, j] = -(i == j) + (gam[j, i] - beta[i] * alpha[j]) / wv[i]
        epsc = eps + np.outer(eta, wv)
        return np.concatenate([eta, eps.ravel(), epsc.ravel()])


ORDER = ("SW_HC", "SW_CR", "NV_HC", "NV_CR", "IG", "H1_HC1", "H1_CR1")


def run(name):
    hdr, dat = read_csv(os.path.join(HERE, "cov_input_%s_data.csv" % name))
    _, braw = read_csv(os.path.join(HERE, "cov_input_%s_braw.csv" % name))
    n = sum(1 for h in hdr if h.startswith("w"))
    col = {h: i for i, h in enumerate(hdr)}
    w = dat[:, :n]
    p = dat[:, n:2 * n]
    x = dat[:, col["lnx"]]
    zi = dat[:, col["z"]]
    d = dat[:, col["d"]] if "d" in col else None
    cl = dat[:, col["cluster"]]
    _, uh = read_csv(os.path.join(HERE, "cov_input_%s_uhat.csv" % name))
    m = Model(w, p, x, zi, d, cl, uh[:, 0])
    phi = m.from_braw(braw)
    # F = d vec(bFull) / d phi (linear map)
    B0 = m.full(np.zeros(m.k)).ravel(order="F")
    F = np.column_stack([m.full(np.eye(m.k)[j]).ravel(order="F") - B0 for j in range(m.k)])
    assert np.allclose(m.full(phi).ravel(order="F"), F @ phi + B0, atol=1e-14)
    covs = m.covariances(phi)
    tau = m.elasticities(phi)
    # elasticity gradient by central differences
    Ge = np.zeros((tau.size, m.k))
    for j in range(m.k):
        hj = 1e-6 * max(1.0, abs(phi[j]))
        up = phi.copy(); up[j] += hj
        dn = phi.copy(); dn[j] -= hj
        Ge[:, j] = (m.elasticities(up) - m.elasticities(dn)) / (2 * hj)
    rows = []
    for mi, tag in enumerate(ORDER, start=1):
        V = covs[tag]
        Vf = F @ V @ F.T
        iu = np.triu_indices(Vf.shape[0])
        for a, b in zip(*iu):
            rows.append((1, mi, a + 1, b + 1, Vf[a, b]))
        se = np.sqrt(np.einsum("ek,kl,el->e", Ge, V, Ge))
        for a, v in enumerate(se):
            rows.append((3, mi, a + 1, 1, v))
    for a, v in enumerate(tau):
        rows.append((2, 0, a + 1, 1, v))
    out = os.path.join(HERE, "cov_python_%s.csv" % name)
    with open(out, "w", newline="") as fh:
        fh.write("kind,method,i,j,value\n")
        for r in rows:
            fh.write("%d,%d,%d,%d,%s\n" % (r[0], r[1], r[2], r[3], repr(float(r[4]))))
    print("wrote %s (%d rows; T=%d n=%d k=%d; stacked vs influence SW rel %.2e)"
          % (os.path.basename(out), len(rows), m.T, m.n, m.k, m.stack_rel))


if __name__ == "__main__":
    for nm in DATASETS:
        run(nm)
    sys.exit(0)
