"""Shared builders for chapter 8 (AG-MG on uniform / scrambled pi-flux, volume-matched pyramid).

Conventions (identical to the v1.1 review script pf.py, vectorised):
  site index i = x*L + y on the periodic L x L torus (L even),
  (K0 phi)_i = sum_{j~i} (phi_i - U_ij phi_j),  U_ji = U_ij^T,
  Landau gauge: U_{(x,y)->(x+1,y)} = I,  U_{(x,y)->(x,y+1)} = (-1)^x I   (every plaquette holonomy = -I).
  A = K0 + (delta - lambda_1) I,  lambda_1 = 4 - 2 sqrt 2  (so lambda_min(A) = delta).
  Smoother: Richardson S = I - omega A (v1.1 Table 4: omega = 0.14, 2 pre + 2 post sweeps).
  2x2 blocks B_(X,Y) = {(2X,2Y), (2X+1,2Y), (2X,2Y+1), (2X+1,2Y+1)}  (this local order is used for p1, p2).
"""
import numpy as np
import scipy.sparse as sp

SQ2 = np.sqrt(2.0)
LAM1 = 4.0 - 2.0 * SQ2
C8, S8 = np.cos(np.pi / 8), np.sin(np.pi / 8)
P1 = np.array([C8, S8, C8, S8]) / SQ2          # valley (0,0) restricted to a block, normalised
P2 = np.array([S8, C8, -S8, -C8]) / SQ2        # valley (0,pi) restricted to a block, normalised


def idx(x, y, L):
    return (np.mod(x, L)) * L + np.mod(y, L)


def K0_scalar(L):
    """Scalar Landau-gauge pi-flux covariant Laplacian (sparse CSR, L^2 x L^2)."""
    x, y = np.meshgrid(np.arange(L), np.arange(L), indexing='ij')
    x = x.ravel(); y = y.ravel()
    i = idx(x, y, L)
    sgn = (-1.0) ** x
    rows = [i, i, i, i, i]
    cols = [i, idx(x + 1, y, L), idx(x - 1, y, L), idx(x, y + 1, L), idx(x, y - 1, L)]
    vals = [4.0 * np.ones(L * L), -np.ones(L * L), -np.ones(L * L), -sgn, -sgn]
    K = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(L * L, L * L))
    K.sum_duplicates()
    return K


def flat_laplacian(L):
    """Flat periodic 5-point Laplacian 4 - shifts on an L x L torus (L >= 3; for L = 2 the +-1 shifts coincide)."""
    x, y = np.meshgrid(np.arange(L), np.arange(L), indexing='ij')
    x = x.ravel(); y = y.ravel()
    i = idx(x, y, L)
    rows = np.concatenate([i, i, i, i, i])
    cols = np.concatenate([i, idx(x + 1, y, L), idx(x - 1, y, L), idx(x, y + 1, L), idx(x, y - 1, L)])
    vals = np.concatenate([4.0 * np.ones(L * L)] + [-np.ones(L * L)] * 4)
    D = sp.csr_matrix((vals, (rows, cols)), shape=(L * L, L * L))
    D.sum_duplicates()
    return D


def A_scalar(L, delta):
    return (K0_scalar(L) + (delta - LAM1) * sp.identity(L * L)).tocsr()


def valley_vectors(L):
    """Exact scalar ground vectors v1 (valley (0,0)) and v2 (valley (0,pi)) of K0_scalar, each normalised."""
    x, y = np.meshgrid(np.arange(L), np.arange(L), indexing='ij')
    x = x.ravel(); y = y.ravel()
    v1 = np.where(x % 2 == 0, C8, S8)
    v2 = np.where(x % 2 == 0, S8, C8) * (-1.0) ** y
    return v1 / np.linalg.norm(v1), v2 / np.linalg.norm(v2)


def block_sites(L):
    """(L/2)^2 x 4 array of site indices, block b = X*(L/2)+Y, local order (0,0),(1,0),(0,1),(1,1)."""
    X, Y = np.meshgrid(np.arange(L // 2), np.arange(L // 2), indexing='ij')
    X = X.ravel(); Y = Y.ravel()
    return np.stack([idx(2 * X, 2 * Y, L), idx(2 * X + 1, 2 * Y, L), idx(2 * X, 2 * Y + 1, L),
                     idx(2 * X + 1, 2 * Y + 1, L)], axis=1)


def P_canonical(L):
    """Canonical 2-slot prolongator (scalar): column 2b = p1 on block b, column 2b+1 = p2. Orthonormal columns."""
    bs = block_sites(L)
    nb = bs.shape[0]
    rows = np.concatenate([bs.ravel(), bs.ravel()])
    cols = np.concatenate([np.repeat(2 * np.arange(nb), 4), np.repeat(2 * np.arange(nb) + 1, 4)])
    vals = np.concatenate([np.tile(P1, nb), np.tile(P2, nb)])
    return sp.csr_matrix((vals, (rows, cols)), shape=(L * L, 2 * nb))


def kron_I(M, d):
    return sp.kron(M, sp.identity(d), format='csr')


def random_so(d, rng):
    Q, R = np.linalg.qr(rng.standard_normal((d, d)))
    Q = Q * np.sign(np.diag(R))
    if np.linalg.det(Q) < 0:
        Q[:, 0] = -Q[:, 0]
    return Q


def blockdiag_gauge(L, d, rng):
    return sp.block_diag([random_so(d, rng) for _ in range(L * L)], format='csr')


def blockqr_P(X, groups, dof):
    """Block-QR prolongator: for each group of sites (rows of `groups`), orthonormal basis of the restriction of X.
    X: (nsites*dof) x Nv;  returns sparse (nsites*dof) x (ngroups*Nv)."""
    n, Nv = X.shape
    ng = groups.shape[0]
    rows, cols, vals = [], [], []
    for b in range(ng):
        ind = np.concatenate([np.arange(c * dof, c * dof + dof) for c in groups[b]])
        Q, _ = np.linalg.qr(X[ind, :])
        rows.append(np.repeat(ind, Nv)); cols.append(np.tile(b * Nv + np.arange(Nv), len(ind))); vals.append(Q.ravel())
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, ng * Nv))


# ---------- closed-form two-grid factor (Theorem 8.5) ----------
def R_of_t(t, delta, omega=0.14, nu=2):
    """Exact per-mode two-grid factor of the ideal 2-slot method on uniform pi-flux, t = cos(phi) in [0,1]."""
    t = np.asarray(t, dtype=float)
    lo = delta + 2 * SQ2 * (1 - t)          # low band  eigenvalue at block momentum theta
    hi = delta + 2 * SQ2 * (1 + t)          # high band eigenvalue
    sL = (1 - omega * lo) ** (2 * nu)
    sH = (1 - omega * hi) ** (2 * nu)
    g2 = hi * (1 - t) / (2 * (delta + 2 * SQ2 * (1 - t ** 2)))
    return sH + (sL - sH) * g2


def t_values(L):
    """t(theta) = sqrt((cos^2(theta_x/2)+cos^2(theta_y/2))/2) over block momenta theta in (4 pi / L) Z^2."""
    j = np.arange(L // 2)
    th = 4 * np.pi * j / L
    cx = np.cos(th / 2) ** 2
    T = np.sqrt((cx[:, None] + cx[None, :]) / 2)
    return np.unique(np.round(T.ravel(), 15))


def rho_TG_formula(L, delta, omega=0.14, nu=2):
    tv = t_values(L)
    r = R_of_t(tv, delta, omega, nu)
    k = np.argmax(r)
    return r[k], tv[k]


def rho_inf_formula(delta, omega=0.14, nu=2, n=200001):
    t = np.linspace(0, 1, n)
    r = R_of_t(t, delta, omega, nu)
    k = np.argmax(r)
    # refine
    lo, hi = t[max(k - 2, 0)], t[min(k + 2, n - 1)]
    tt = np.linspace(lo, hi, 20001)
    rr = R_of_t(tt, delta, omega, nu)
    k2 = np.argmax(rr)
    return rr[k2], tt[k2]


# ---------- volume-matched pyramid ----------
def pyramid(L, w0=1.0, eta=0.5, tau0=1.0, periodic=False, alpha_tau=0.0, mass_matched=True):
    """b_rg = 2 pyramid over an L x L base (L = 2^n), levels z = 0..Z-1, Z = log2 L + 1 (apex 1x1).
    Horizontal edges on level z: weight 4^z w0 (nearest neighbours, free or periodic boundary).
    Vertical edges child(level z) -> parent(level z+1): weight eta 4^z w0 per child.
    Masses: m_z = 4^z tau0^2 e^{2 alpha_tau z} (mass_matched) or 1 (plain graph Laplacian).
    Returns (K, Mdiag, level_of_vertex)."""
    Z = int(round(np.log2(L))) + 1
    offs = []; n = 0
    for z in range(Z):
        offs.append(n); n += (L >> z) ** 2
    I_all, J_all, W_all = [], [], []
    Mdiag = np.zeros(n); lev = np.zeros(n, dtype=int)
    for z in range(Z):
        Lz = L >> z
        x, y = np.meshgrid(np.arange(Lz), np.arange(Lz), indexing='ij')
        x = x.ravel(); y = y.ravel()
        base = offs[z]
        vid = base + x * Lz + y
        Mdiag[vid] = (4.0 ** z) * tau0 ** 2 * np.exp(2 * alpha_tau * z) if mass_matched else 1.0
        lev[vid] = z
        w = (4.0 ** z) * w0
        if Lz > 1:
            for (dx, dy) in [(1, 0), (0, 1)]:
                if periodic:
                    if Lz == 2:     # avoid double edge on a 2-cycle: keep a single edge of the same weight
                        mask = (x + dx < Lz) & (y + dy < Lz)
                        I_all.append(vid[mask]); J_all.append(base + (x[mask] + dx) * Lz + (y[mask] + dy)); W_all.append(np.full(mask.sum(), w))
                    else:
                        I_all.append(vid); J_all.append(base + ((x + dx) % Lz) * Lz + (y + dy) % Lz); W_all.append(np.full(Lz * Lz, w))
                else:
                    mask = (x + dx < Lz) & (y + dy < Lz)
                    I_all.append(vid[mask]); J_all.append(base + (x[mask] + dx) * Lz + (y[mask] + dy)); W_all.append(np.full(mask.sum(), w))
        if z < Z - 1:
            par = offs[z + 1] + (x // 2) * (Lz // 2) + (y // 2)
            I_all.append(vid); J_all.append(par); W_all.append(np.full(Lz * Lz, eta * (4.0 ** z) * w0))
    I_all = np.concatenate(I_all); J_all = np.concatenate(J_all); W_all = np.concatenate(W_all)
    r = np.concatenate([I_all, J_all, I_all, J_all]); c = np.concatenate([I_all, J_all, J_all, I_all])
    v = np.concatenate([W_all, W_all, -W_all, -W_all])
    K = sp.csr_matrix((v, (r, c)), shape=(n, n))
    K.sum_duplicates()
    return K, Mdiag, lev


def twogrid_sparse(A, P, omega=0.14, nu=2, tol=1e-10):
    """||E_TG||_A for E = S^nu (I - P Ac^{-1} P^T A) S^nu, S = I - omega A: largest generalized eigenvalue of
    (S^nu (A - A P Ac^{-1} P^T A) S^nu, A) by Lanczos (E is A-self-adjoint and A-positive semidefinite)."""
    import scipy.sparse.linalg as spla
    A = A.tocsc(); n = A.shape[0]
    Ac = (P.T @ A @ P).tocsc()
    luc = spla.splu(Ac)
    luA = spla.splu(A)

    def Sapply(x):
        for _ in range(nu):
            x = x - omega * (A @ x)
        return x

    def Bmv(x):
        y = Sapply(x)
        Ay = A @ y
        return Sapply(Ay - A @ (P @ luc.solve(P.T @ Ay)))

    Bop = spla.LinearOperator((n, n), matvec=Bmv, dtype=float)
    Minv = spla.LinearOperator((n, n), matvec=luA.solve, dtype=float)
    w = spla.eigsh(Bop, k=1, M=A, Minv=Minv, which='LA', tol=tol, return_eigenvectors=False)
    return float(w.max())


def cheb_filter(A, V, lam_lo, lam_hi, k):
    """p_k(A) V with p_k the degree-k Chebyshev polynomial on [lam_lo, lam_hi] normalised by p_k(0) = 1."""
    if k == 0:
        return V.copy()
    c, e = (lam_hi + lam_lo) / 2, (lam_hi - lam_lo) / 2
    s1 = c / e
    s_prev, s_cur = 1.0, s1
    Y_prev = V
    Y = V - (A @ V) / c
    for _ in range(1, k):
        s_next = 2 * s1 * s_cur - s_prev
        Y_next = (2 * s1 * s_cur / s_next) * (Y - (A @ Y) / c) - (s_prev / s_next) * Y_prev
        Y_prev, Y = Y, Y_next
        s_prev, s_cur = s_cur, s_next
    return Y


def piflux_links_dh(L, dh):
    """Uniform pi-flux links in Landau gauge as arrays Ux[x,y], Uy[x,y] (dh x dh) for edges (x,y)->(x+1,y), (x,y)->(x,y+1)."""
    I = np.eye(dh)
    Ux = np.broadcast_to(I, (L, L, dh, dh)).copy()
    Uy = np.array([[((-1.0) ** x) * I for y in range(L)] for x in range(L)])
    return Ux, Uy


def K0_from_links(Ux, Uy):
    """Covariant Laplacian (K phi)_i = sum_j (phi_i - U_ij phi_j) from forward links, U_ji = U_ij^T."""
    L, _, dh, _ = Ux.shape
    n = L * L * dh
    rows, cols, vals = [], [], []
    x, y = np.meshgrid(np.arange(L), np.arange(L), indexing='ij')
    x = x.ravel(); y = y.ravel()
    i = idx(x, y, L)
    a, b = np.meshgrid(np.arange(dh), np.arange(dh), indexing='ij')
    a = a.ravel(); b = b.ravel()
    for (U, dx, dy) in [(Ux, 1, 0), (Uy, 0, 1)]:
        j = idx(x + dx, y + dy, L)
        Ue = U.reshape(L * L, dh, dh)
        # block (i, j) = -U_ij ; block (j, i) = -U_ij^T
        rows.append((i[:, None] * dh + a[None, :]).ravel()); cols.append((j[:, None] * dh + b[None, :]).ravel())
        vals.append(-Ue[:, a, b].ravel())
        rows.append((j[:, None] * dh + b[None, :]).ravel()); cols.append((i[:, None] * dh + a[None, :]).ravel())
        vals.append(-Ue[:, a, b].ravel())
    rows.append(np.arange(n)); cols.append(np.arange(n)); vals.append(4.0 * np.ones(n))
    K = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
    K.sum_duplicates()
    K.eliminate_zeros()
    return K
