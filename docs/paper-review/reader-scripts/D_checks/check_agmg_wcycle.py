"""Simplified implementation of Algorithm 2 (Mode I AG-MG) on uniform / scrambled pi-flux, d_h = 4.
Unspecified paper hyperparameters are filled with explicit choices (marked CHOICE)."""
import numpy as np
import scipy.sparse as sp
import sys

mu, omega0, dh, Nv = 0.01, 0.14, 4, 8
rng = np.random.default_rng(7)

def rand_so(d):
    Q, R = np.linalg.qr(rng.normal(size=(d, d)))
    Q = Q @ np.diag(np.sign(np.diag(R)))
    if np.linalg.det(Q) < 0:
        Q[:, 0] *= -1
    return Q

def build_A0(L, scramble):
    idx = lambda x, y: (x % L) * L + (y % L)
    rows, cols, vals = [], [], []
    g = [rand_so(dh) if scramble else np.eye(dh) for _ in range(L * L)]
    def add_block(i, j, M):
        for a in range(dh):
            for b in range(dh):
                if M[a, b] != 0:
                    rows.append(i * dh + a); cols.append(j * dh + b); vals.append(M[a, b])
    lam1 = 4 - 2 * np.sqrt(2)
    for x in range(L):
        for y in range(L):
            i = idx(x, y)
            add_block(i, i, (4 + mu - lam1) * np.eye(dh))
            for (j, s) in [(idx(x + 1, y), 1.0), (idx(x, y + 1), (-1.0) ** x)]:
                # link U_ij in Landau gauge = s I ; scrambled: g_i U g_j^T
                Uij = g[i] @ (s * np.eye(dh)) @ g[j].T
                add_block(i, j, -Uij); add_block(j, i, -Uij.T)
    A = sp.csr_matrix((vals, (rows, cols)), shape=(L * L * dh, L * L * dh))
    return A

def gershgorin(A):
    A = sp.csr_matrix(A) if sp.issparse(A) else sp.csr_matrix(A)
    return np.max(np.abs(A).sum(axis=1))

def chebyshev(A, X, lo, hi, deg):
    """Chebyshev polynomial filter damping [lo, hi]; returns p(A) X normalised (3-term recurrence)."""
    theta, delta = (hi + lo) / 2, (hi - lo) / 2
    sigma1 = theta / delta
    Y0 = X
    Y1 = (A @ X - theta * X) / (-delta) * 1.0
    sigma = sigma1
    for _ in range(2, deg + 1):
        sigma_new = 1.0 / (2 * sigma1 - sigma)
        Y2 = 2 * sigma_new / delta * (theta * Y1 - A @ Y1) - sigma * sigma_new * Y0
        Y0, Y1, sigma = Y1, Y2, sigma_new
    return Y1

def block_qr(X, L, ncols, d):
    """2x2 block QR on an L x L grid with d dofs per site; returns sparse P (n x (L/2)^2*ncols)."""
    idx = lambda x, y: (x % L) * L + (y % L)
    n = L * L * d
    rows, cols, vals = [], [], []
    b = 0
    for X0 in range(L // 2):
        for Y0 in range(L // 2):
            sites = [idx(2 * X0, 2 * Y0), idx(2 * X0 + 1, 2 * Y0), idx(2 * X0, 2 * Y0 + 1), idx(2 * X0 + 1, 2 * Y0 + 1)]
            r = np.concatenate([np.arange(s * d, (s + 1) * d) for s in sites])
            Q, R = np.linalg.qr(X[r, :])
            Q = Q[:, :ncols]
            for a in range(len(r)):
                for k in range(ncols):
                    rows.append(r[a]); cols.append(b * ncols + k); vals.append(Q[a, k])
            b += 1
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, b * ncols))

def setup(A0, L, stages):
    lmax = gershgorin(A0)
    X = rng.normal(size=(A0.shape[0], Nv))
    for (lo, deg) in stages:                     # CHOICE: nested stages (lambda_lo^(m), degree)
        X = chebyshev(A0, X, lo, lmax, deg)
        X, _ = np.linalg.qr(X)                   # 8x8 Gram-Schmidt (global)
    As, Ps = [A0], []
    Lz, d, Xz = L, dh, X
    while Lz >= 4:                               # coarsen until 2x2 coarse grid  (CHOICE: stop at Lz=2)
        Az = As[-1]
        if len(Ps) >= 1:                         # 4 coarse Chebyshev sweeps (CHOICE: lo=mu-scaled)
            lm = gershgorin(Az)
            Xz = chebyshev(Az, Xz, 0.05 * lm, lm, 4)
            Xz, _ = np.linalg.qr(Xz)
        P = block_qr(Xz, Lz, 2 * dh, d)
        Ac = (P.T @ Az @ P)
        Ac = sp.csr_matrix(Ac)
        Ps.append(P); As.append(Ac)
        Xz = P.T @ Xz
        Lz //= 2; d = 2 * dh
    return As, Ps, X

def smooth(A, x, b, w, nu):
    for _ in range(nu):
        x = x + w * (b - A @ x)
    return x

def cycle(As, Ps, ws, z, x, b, gamma=2, nu=2):
    A = As[z]
    if z == len(As) - 1:
        return np.linalg.solve(A.toarray(), b)
    x = smooth(A, x, b, ws[z], nu)
    r = b - A @ x
    rc = Ps[z].T @ r
    ec = np.zeros(rc.shape[0])
    for _ in range(gamma if z + 1 < len(As) - 1 else 1):
        ec = cycle(As, Ps, ws, z + 1, ec, rc, gamma, nu)
    x = x + Ps[z] @ ec
    x = smooth(A, x, b, ws[z], nu)
    return x

def asym_rate(As, Ps, ws, ncyc=60, gamma=2):
    A = As[0]
    e = rng.normal(size=A.shape[0])
    b = np.zeros_like(e)
    norms = []
    for k in range(ncyc):
        e = cycle(As, Ps, ws, 0, e, b, gamma)
        norms.append(np.sqrt(e @ (A @ e)))
    return norms[-1] / norms[-2], (norms[-1] / norms[9]) ** (1 / (ncyc - 10))

rho_bare = (1 - omega0 * mu) ** 4
stages = [(0.6, 12), (0.25, 16), (0.1, 24), (0.04, 32), (0.02, 48)]
for L, scr in [(8, False), (16, False), (16, True), (32, True)]:
    A0 = build_A0(L, scr)
    As, Ps, X = setup(A0, L, stages)
    ws = [omega0] + [1.0 / gershgorin(Az) for Az in As[1:]]     # CHOICE: coarse omega = 1/Gershgorin
    r_last, r_avg = asym_rate(As, Ps, ws)
    # two-grid with exact coarse solve on level 1
    r2_last, r2_avg = asym_rate(As[:2], Ps[:1], ws[:2])
    nnz_row = [As[k].nnz / As[k].shape[0] for k in range(len(As))]
    dims = [As[k].shape[0] for k in range(len(As))]
    print(f"L={L} scrambled={scr}: levels={len(As)} dims={dims} nnz/row={np.round(nnz_row,1).tolist()}  "
          f"rho_2G={r2_avg:.3f}  rho_W={r_avg:.3f}  speedup_W={np.log(r_avg) / np.log(rho_bare):.1f}x")
    sys.stdout.flush()
