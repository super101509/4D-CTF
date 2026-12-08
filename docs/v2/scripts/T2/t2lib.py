"""Shared helpers for chapter 2 (regeneration chain) of the 4D-CTF v2.0 theory revision.

Conventions (all scripts):
  E(U)      = (mu/4) * Delta4(U),  Delta4(U) = d - sum_ab U_ab^4      (l4 crystal potential)
  metric    = Frobenius <X,Y> = tr(X^T Y) on T_U SO(d) = U so(d)        (bi-invariant)
  d_F(U,V)  = || log(U^T V) ||_F  (principal log);  single-plane angle phi  <->  d_F = sqrt(2) phi
  grad E(U) = U skew(U^T nabla E) = -mu U skew(U^T U^{o3})
  R(s)      = mu^{-1} dE/ds along the minimizing geodesic from I (radial restoring force)
  g(phi)    = sqrt2 (cos^3 phi sin phi - phi sin^2 phi)   (chapter-1 lower bound: R(s) >= g(s/sqrt2))
  Gam(s)    = sqrt2 g(s/sqrt2)                            (lock function, max = eps_prov = 0.48960496)
"""
import numpy as np
from scipy.optimize import brentq, minimize_scalar

SQ2 = np.sqrt(2.0)


# ----------------------------------------------------------------- scalar profile functions
def g(phi):
    return SQ2 * (np.cos(phi) ** 3 * np.sin(phi) - phi * np.sin(phi) ** 2)


def gs(s):
    """lower bound on the radial force R at distance s (chapter 1)."""
    return g(s / SQ2)


def Gam(s):
    return SQ2 * g(s / SQ2)


def Rcp(s):
    """exact radial force on a coordinate-plane geodesic: sin(4 phi)/(2 sqrt2), phi = s/sqrt2."""
    return np.sin(2 * SQ2 * s) / (2 * SQ2)


def s_fwd(D):
    """forward bound: Delta4 <= D (< 1)  =>  d_F <= sqrt2 * (1/2) asin(sqrt D)."""
    return SQ2 * 0.5 * np.arcsin(np.sqrt(D))


def s_rev(D):
    """reverse bound: d_F <= sqrt(D/2)  =>  Delta4 <= D."""
    return np.sqrt(D / 2.0)


def eps4(d, delta):
    """|Delta4(Q) - Delta4(X)| <= eps4 for X with ||X^T X - I||_F <= delta, Q = polar(X)."""
    M = np.sqrt(1.0 + delta)
    eta = delta / (1.0 + np.sqrt(1.0 - delta))
    return np.sqrt(d) * (1 + M + M ** 2 + M ** 3) * eta


def constants(d=16, delta_inv=1e-5, D_in=0.960, D_out=0.413):
    e4 = eps4(d, delta_inv)
    phi_crit = brentq(g, 0.3, 0.9)
    s_crit = SQ2 * phi_crit
    res = minimize_scalar(lambda p: -g(p), bounds=(0.2, 0.6), method='bounded',
                          options={'xatol': 1e-13})
    phi_opt = res.x
    c = dict(eps4=e4, phi_crit=phi_crit, s_crit=s_crit, phi_opt=phi_opt, s_opt=SQ2 * phi_opt,
             eps_prov=SQ2 * g(phi_opt),
             s_in=s_fwd(D_in),                       # entry gate certifies d_F <= s_in
             s_in_eps=s_fwd(min(D_in, 1.0)),         # gate tests Delta4(X) <= D_in - eps4 => Delta4(Q) <= D_in
             s_out=s_fwd(D_out + e4),                # exit gate certifies d_F <= s_out
             s_out_noeps=s_fwd(D_out),
             s_exit_conv=s_rev(D_out - e4),          # d_F <= this  =>  exit gate fires
             s_acc=s_rev(D_in - 2 * e4),             # d_F <= this  =>  entry gate accepts
             d_min=np.pi / SQ2, r_vor=np.pi / (2 * SQ2))
    return c


# ----------------------------------------------------------------- matrices
def skew(M):
    return 0.5 * (M - M.T)


def sym(M):
    return 0.5 * (M + M.T)


def Delta4(X):
    return X.shape[0] - np.sum(X ** 4)


def gradE(U, mu):
    return -mu * U @ skew(U.T @ U ** 3)


def dF_I(U):
    """geodesic distance from I (U orthogonal, no eigenvalue -1)."""
    w = np.linalg.eigvals(U)
    return float(np.sqrt(np.sum(np.angle(w) ** 2)))


def log_orth(U):
    """principal real logarithm of an orthogonal U (no eigenvalue -1), via real Schur form."""
    from scipy.linalg import schur
    T, Z = schur(U, output='real')
    d = U.shape[0]
    L = np.zeros((d, d))
    i = 0
    while i < d:
        if i + 1 < d and abs(T[i + 1, i]) > 1e-14:
            c = 0.5 * (T[i, i] + T[i + 1, i + 1])
            sn = 0.5 * (T[i + 1, i] - T[i, i + 1])
            th = np.arctan2(sn, c)
            L[i + 1, i] = th
            L[i, i + 1] = -th
            i += 2
        else:
            i += 1
    Om = Z @ L @ Z.T
    return skew(Om)


def expm_skew(Om):
    from scipy.linalg import expm
    return expm(Om)


def polar(X):
    U, S, Vt = np.linalg.svd(X)
    return U @ Vt


def T2(A):
    return np.eye(A.shape[0]) + A + 0.5 * A @ A


def RNS(Y):
    return 0.5 * Y @ (3.0 * np.eye(Y.shape[0]) - Y.T @ Y)


def dperp(X):
    return float(np.linalg.norm(X.T @ X - np.eye(X.shape[0])))


def radial_R(U):
    """R = mu^{-1} dE/ds along the geodesic from I through U  (U = exp(s Om_hat))."""
    Om = log_orth(U)
    s = np.linalg.norm(Om)
    Oh = Om / s
    return -np.sum(U ** 3 * (U @ Oh)), s


def rand_skew(rng, d, kind='haar'):
    if kind == 'haar':
        A = rng.standard_normal((d, d))
        A = A - A.T
    elif kind == 'planes':
        Q, _ = np.linalg.qr(rng.standard_normal((d, d)))
        A = np.zeros((d, d))
        for k in range(int(rng.integers(1, d // 2 + 1))):
            u, v = Q[:, 2 * k], Q[:, 2 * k + 1]
            A += rng.uniform(0.1, 1.0) * (np.outer(v, u) - np.outer(u, v))
    elif kind == 'coord':
        A = np.zeros((d, d))
        p, q = rng.choice(d, 2, replace=False)
        A[q, p] = 1.0
        A[p, q] = -1.0
    else:
        raise ValueError(kind)
    return A / np.linalg.norm(A)


def vec2skew(x, d):
    A = np.zeros((d, d))
    iu = np.triu_indices(d, 1)
    A[iu] = x
    A = A - A.T
    return A / np.linalg.norm(A)


# ----------------------------------------------------------------- the regeneration step
def t2ns_step(X, h, mu, m=1, dtype=np.float64):
    A = (h * mu) * skew(X.T @ X ** 3)
    I = np.eye(X.shape[0], dtype=dtype)
    Y = X @ (I + A + (0.5 * A) @ A)
    for _ in range(m):
        Y = 0.5 * Y @ (3.0 * I - Y.T @ Y)
    return Y.astype(dtype)


def schedule_h(k, sched):
    """sched = [(n1,h1),(n2,h2),...]; step index k = 0,1,2,... ; last h is kept afterwards."""
    acc = 0
    for n, h in sched:
        acc += n
        if k < acc:
            return h
    return sched[-1][1]
