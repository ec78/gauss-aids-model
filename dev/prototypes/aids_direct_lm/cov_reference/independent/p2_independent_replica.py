"""Independent numpy replica of the A1 covariance protocol, sections 3, 4 and 7.2.

Written by the P2 reviewer from dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md
(PR #27, v2.1) and Newey and McFadden (1994), section 6 (two-step
estimators), without reading quaidsdirectcov.src or sym_cov_reference.py.
Model definitions (residual, index map, full map) were taken from the frozen
MVP files quaidsdirect.src / quaidsdirectsym.src and from the shipped
src/quaidsiv.src and src/quaidsrobust.src, which the protocol cites.

Construction (differs from the implementer's replica by design):
  * analytic Jacobian of the fitted shares in theta (GAUSS's free order);
  * V_SW computed in the Newey-McFadden Theorem 6.1 form
        V = G_theta^-1 E[(g + G_pi psi_pi)(g + G_pi psi_pi)'] G_theta^-T / T
    with G_theta, G_pi from ANALYTIC derivatives of the stacked moments
    (no finite differences anywhere), and cross-checked against the
    full stacked-GMM inverse of the block-triangular Jacobian;
  * bFull map M built by applying the adding-up/homogeneity recovery to
    unit vectors; elasticity gradient analytic in bFull coordinates.

Inputs: a CSV with w1..wn, p1..pn (log prices), lnx, z, [d], and the
GAUSS bRaw (ng x n1) and uhat (= mOut.u). Usage:
    python -I p2_independent_replica.py <data.csv> <braw.csv> <uhat.csv> <out.npz> [clusterCol]
numpy only.
"""
import sys
import numpy as np


def read_csv(path):
    with open(path) as f:
        head = f.readline().strip().split(",")
    x = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    return head, x


def free_index(ng, n1):
    """GAUSS _quaidsDirectSymIndex: vec(bRaw) position -> 0-based free index."""
    nint = ng - n1 - 2
    # xpnd(seqa(1,1,m)): lower triangle filled row-wise, symmetric.
    vmap = np.zeros((n1, n1), dtype=int)
    k = 0
    for r in range(n1):
        for c in range(r + 1):
            vmap[r, c] = vmap[c, r] = k
            k += 1
    m0 = (ng - n1) * n1
    idx = np.zeros(ng * n1, dtype=int)
    j = 0
    for c in range(n1):
        for r in range(ng):
            if nint <= r < nint + n1:
                idx[c * ng + r] = m0 + vmap[r - nint, c]
            else:
                idx[c * ng + r] = j
                j += 1
    return idx


def model(data_head, data, braw, uhat, cluster_col):
    col = {h: i for i, h in enumerate(data_head)}
    n = sum(1 for h in data_head if h.startswith("w") and h[1:].isdigit())
    n1 = n - 1
    T = data.shape[0]
    W = data[:, [col["w%d" % (i + 1)] for i in range(n)]]
    P = data[:, [col["p%d" % (i + 1)] for i in range(n)]]
    x = data[:, col["lnx"]]
    z_instr = data[:, col["z"]]
    D = data[:, [col["d"]]] if "d" in col else np.zeros((T, 0))
    clu = data[:, col[cluster_col]] if cluster_col in col else None
    C = np.hstack([np.ones((T, 1)), D])          # intcptFull
    nint = C.shape[1]
    ng = nint + n1 + 2
    assert braw.shape == (ng, n1)
    R = P[:, :n1] - P[:, [n1]]                   # relative log prices
    pn = P[:, n1]

    alpha = braw[:nint, :]                       # nint x n1
    Gam = braw[nint:nint + n1, :]                # n1 x n1 (row price j, col eq i)
    beta = braw[nint + n1, :]
    rho = braw[nint + n1 + 1, :]

    at = C @ alpha                               # T x n1, alpha_i(t)
    a = pn + np.sum(R * at, 1) + 0.5 * np.sum((R @ Gam) * R, 1)
    lx = x - a
    u = uhat
    F = at + R @ Gam + np.outer(lx, beta) + np.outer(u, rho)
    e = W[:, :n1] - F

    # ---- analytic Jacobian dF/d vec(bRaw) (column-major, eq-major), then
    # chain to theta through the symmetric index map.
    idx = free_index(ng, n1)
    kS = idx.max() + 1
    Jr = np.zeros((T, n1, ng * n1))              # dF_i / d bRaw[r, c]
    for c in range(n1):
        base = c * ng
        for k in range(nint):                    # alpha_kc
            # direct term in eq c, index term in every eq via -beta_i da/dalpha_kc
            Jr[:, c, base + k] += C[:, k]
            Jr[:, :, base + k] += -np.outer(C[:, k] * R[:, c], beta)
        for j in range(n1):                      # Gam[j, c] as a raw (unsymmetrized) entry
            Jr[:, c, base + nint + j] += R[:, j]
            # da/dGam[j,c] = 0.5 * R_j R_c (raw entry; symmetric pair sums to R_j R_c)
            Jr[:, :, base + nint + j] += -np.outer(0.5 * R[:, j] * R[:, c], beta)
        Jr[:, c, base + nint + n1] += lx         # beta_c
        Jr[:, c, base + nint + n1 + 1] += u      # rho_c
    Tm = np.zeros((ng * n1, kS))
    Tm[np.arange(ng * n1), idx] = 1.0
    J = Jr @ Tm                                  # T x n1 x kS, dF/dtheta

    # ---- check the stated identity vec(bRaw) = T theta
    theta = np.zeros(kS)
    theta[idx] = braw.T.reshape(-1)
    assert np.allclose(Tm @ theta, braw.T.reshape(-1), atol=0, rtol=0)

    # ---- first stage: z = [intcptFull, rel prices 1..n1, p_n abs, instr]
    Z = np.hstack([C, R, pn[:, None], z_instr[:, None]])
    pihat = np.linalg.solve(Z.T @ Z, Z.T @ x)
    zcheck = np.max(np.abs(x - Z @ pihat - u))

    return dict(n=n, n1=n1, T=T, ng=ng, nint=nint, kS=kS, idx=idx, Tm=Tm,
                J=J, e=e, Z=Z, u=u, rho=rho, lx=lx, C=C, R=R, clu=clu,
                braw=braw, zcheck=zcheck, theta=theta)


def full_map(ng, n1, nint):
    """M, m0 with vec(bFull) = M vec(bRaw) + m0 (column-major, (ng+1) x n)."""
    def full(raw):
        gam = raw[nint:nint + n1, :]
        f = np.vstack([raw[:nint, :], gam, -gam.sum(0, keepdims=True), raw[nint + n1:, :]])
        f = np.hstack([f, -f.sum(1, keepdims=True)])
        return f
    m0 = full(np.zeros((ng, n1)))
    m0[0, -1] += 1.0
    M = np.zeros(((ng + 1) * (n1 + 1), ng * n1))
    for k in range(ng * n1):
        r = np.zeros(ng * n1)
        r[k] = 1.0
        M[:, k] = full(r.reshape(n1, ng).T).T.reshape(-1)
    return M, m0.T.reshape(-1)


def covariances(m):
    T, n1, ng, kS = m["T"], m["n1"], m["ng"], m["kS"]
    J, e, Z, u, rho = m["J"], m["e"], m["Z"], m["u"], m["rho"]
    Sig = e.T @ e / T
    Si = np.linalg.inv(Sig)
    # moments (per observation)
    g = np.einsum("tik,ij,tj->tk", J, Si, e)                 # T x kS
    h = Z * u[:, None]                                       # T x kz
    # analytic Jacobians of the stacked moments (Q9: GN, J held fixed)
    A = np.einsum("tik,ij,tjl->kl", J, Si, J) / T            # -dg/dtheta
    Cm = np.einsum("tik,ij,j,tq->kq", J, Si, rho, Z) / T     # dg/dpi  (de/dpi = rho z')
    Q = Z.T @ Z / T                                          # -dh/dpi
    Ai = np.linalg.inv(A)
    Qi = np.linalg.inv(Q)
    # Newey-McFadden Thm 6.1: first-step influence psi_pi = Q^-1 h
    adj = g + (h @ Qi.T) @ Cm.T
    psi = adj @ Ai.T                                         # T x kS
    psin = g @ Ai.T
    cHC = T / (T - ng)
    out = {}
    out["V_SW_HC"] = cHC * psi.T @ psi / T**2
    out["NV_HC"] = cHC * psin.T @ psin / T**2
    out["IG"] = Ai / T
    # stacked-GMM cross-check: full inverse of the block-triangular Jacobian
    kz = Z.shape[1]
    Gs = np.block([[-A, Cm], [np.zeros((kz, kS)), -Q]])
    mom = np.hstack([g, h])
    Gi = np.linalg.inv(Gs)
    Vstack = cHC * Gi @ (mom.T @ mom / T) @ Gi.T / T
    out["_stack_vs_if"] = np.linalg.norm(Vstack[:kS, :kS] - out["V_SW_HC"]) / np.linalg.norm(out["V_SW_HC"])
    # cluster forms
    clu = m["clu"]
    if clu is not None:
        labs = np.unique(clu)
        G = len(labs)
        Dm = (clu[:, None] == labs[None, :]).astype(float)
        cCR = G / (G - 1) * (T - 1) / (T - ng)
        ps = Dm.T @ psi
        pn_ = Dm.T @ psin
        out["V_SW_CR"] = cCR * ps.T @ ps / T**2
        out["NV_CR"] = cCR * pn_.T @ pn_ / T**2
        out["_G"] = G
    # H1: 0.6.1 per-equation OLS bread, HC1/CR1 meat, mapped by P V P'
    X = np.hstack([m["C"], m["R"], m["lx"][:, None], u[:, None]])
    k = X.shape[1]
    XXi = np.linalg.inv(X.T @ X)
    Infl = np.hstack([X * e[:, [i]] for i in range(n1)])
    bread = np.kron(np.eye(n1), XXi)
    Tm = m["Tm"]
    Pm = Tm.T / Tm.sum(0)[:, None]
    for nm, D_ in (("HC", None), ("CR", clu)):
        if D_ is None:
            InflG, G = Infl, T
        else:
            labs = np.unique(D_)
            G = len(labs)
            InflG = (D_[:, None] == labs[None, :]).astype(float).T @ Infl
        c = G / (G - 1) * (T - 1) / (T - k)
        Vr = bread @ (c * InflG.T @ InflG) @ bread
        out["H1_" + nm] = Pm @ Vr @ Pm.T
        out["_H1raw_" + nm] = Vr
    out["Sigma"] = Sig
    return out


def elasticities(m, bfull, mu=1.0):
    """eta (n), eps (n x n, row eq i, col price j), epsc; analytic gradient wrt vec(bFull)."""
    n, nint, n1 = m["n"], m["nint"], m["n1"]
    nr = bfull.shape[0]
    a0 = bfull[0, :]
    Gf = bfull[nint:nint + n, :].T          # Gf[i, j] = gamma for eq i, price j
    b = bfull[nint + n, :]
    w = a0 + b * mu
    eta = 1 + b / w
    eps = -np.eye(n) + (Gf - np.outer(b, a0)) / w[:, None]
    epsc = eps + np.outer(eta, w)

    def pos(r, c):                           # index into vec(bFull) column-major
        return c * nr + r
    K = nr * n
    gEta = np.zeros((n, K))
    gEps = np.zeros((n, n, K))
    dw = np.zeros((n, K))                    # dw_i/d bFull
    for i in range(n):
        dw[i, pos(0, i)] = 1.0
        dw[i, pos(nint + n, i)] = mu
    for i in range(n):
        gEta[i, pos(nint + n, i)] += 1 / w[i]
        gEta[i] += -b[i] / w[i] ** 2 * dw[i]
        for j in range(n):
            num = Gf[i, j] - b[i] * a0[j]
            gEps[i, j, pos(nint + j, i)] += 1 / w[i]
            gEps[i, j, pos(nint + n, i)] += -a0[j] / w[i]
            gEps[i, j, pos(0, j)] += -b[i] / w[i]
            gEps[i, j] += -num / w[i] ** 2 * dw[i]
    gEpsc = gEps + np.einsum("ik,j->ijk", gEta, w) + np.einsum("i,jk->ijk", eta, dw)
    vals = np.concatenate([eta, eps.reshape(-1), epsc.reshape(-1)])
    grad = np.vstack([gEta, gEps.reshape(n * n, K), gEpsc.reshape(n * n, K)])
    return vals, grad


def main():
    dpath, bpath, upath, opath = sys.argv[1:5]
    cluster_col = sys.argv[5] if len(sys.argv) > 5 else "cluster"
    dh, data = read_csv(dpath)
    _, braw = read_csv(bpath)
    _, uh = read_csv(upath)
    m = model(dh, data, braw, uh[:, 0], cluster_col)
    cv = covariances(m)
    M, m0 = full_map(m["ng"], m["n1"], m["nint"])
    MT = M @ m["Tm"]
    bfull = (M @ braw.T.reshape(-1) + m0).reshape(m["n"], m["ng"] + 1).T
    ev, eg = elasticities(m, bfull)
    # numerical check of the analytic elasticity gradient (for this replica only)
    def evf(vecfull):
        return elasticities(m, vecfull.reshape(m["n"], m["ng"] + 1).T)[0]
    vf = bfull.T.reshape(-1)
    fd = np.zeros_like(eg)
    for k in range(vf.size):
        hk = 1e-6 * max(1, abs(vf[k]))
        up, dn = vf.copy(), vf.copy()
        up[k] += hk
        dn[k] -= hk
        fd[:, k] = (evf(up) - evf(dn)) / (2 * hk)
    res = dict(bfull=bfull, elas=ev, elasGrad=eg, MT=MT, zcheck=m["zcheck"],
               theta=m["theta"], gradFDmax=np.max(np.abs(fd - eg)))
    for key, V in cv.items():
        if key.startswith("_") or key == "Sigma":
            continue
        Vf = MT @ V @ MT.T
        res[key] = V
        res[key + "_full"] = Vf
        res[key + "_seFull"] = np.sqrt(np.clip(np.diag(Vf), 0, None))
        res[key + "_seElas"] = np.sqrt(np.einsum("ik,kl,il->i", eg, Vf, eg))
    np.savez(opath, **res)
    print("T=%d n=%d ng=%d kS=%d kz=%d" % (m["T"], m["n"], m["ng"], m["kS"], m["Z"].shape[1]))
    print("Z check max|x - Z pi - u| = %.3e" % m["zcheck"])
    print("stacked-GMM vs influence form, rel Frobenius = %.3e" % cv["_stack_vs_if"])
    print("elasticity gradient analytic vs FD, max abs = %.3e" % res["gradFDmax"])
    for key in sorted(k for k in cv if not k.startswith("_") and k != "Sigma"):
        print("%-8s ||V||_F=%.6e  min eig=%.3e" % (key, np.linalg.norm(cv[key]), np.linalg.eigvalsh(cv[key]).min()))


if __name__ == "__main__":
    main()
