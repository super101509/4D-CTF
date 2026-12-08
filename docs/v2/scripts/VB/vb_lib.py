"""Shared helpers for task VB (v2.0 Sec. 4.2 regeneration algebra, gates, step counts).

Conventions (readings stated in the report):
  Delta4(X)      = d - sum_ab X_ab^4
  delta_perp(X)  = ||X^T X - I||_F      (Frobenius orthogonality defect)
  delta_2(X)     = ||X^T X - I||_2      (spectral orthogonality defect)
  d_F(Q,P)       = ||log(P^T Q)||_F     (bi-invariant Frobenius geodesic distance), phi = d_F/sqrt2
  theta_max      = largest principal angle of P^T Q
  T2(A)          = I + A + A^2/2
  R_NS(Y)        = Y (3I - Y^T Y)/2
"""
import numpy as np
from scipy.linalg import expm, polar as _polar, schur
from scipy.optimize import linear_sum_assignment

SQ2 = np.sqrt(2.0)


def skew(M):
    return 0.5 * (M - M.T)


def sym(M):
    return 0.5 * (M + M.T)


def delta4(X):
    return X.shape[0] - np.sum(X ** 4)


def dperp(X):
    d = X.shape[0]
    return np.linalg.norm(X.T @ X - np.eye(d), 'fro')


def d2(X):
    d = X.shape[0]
    return np.linalg.norm(X.T @ X - np.eye(d), 2)


def T2(A):
    d = A.shape[0]
    return np.eye(d) + A + 0.5 * (A @ A)


def RNS(Y):
    d = Y.shape[0]
    return 0.5 * Y @ (3.0 * np.eye(d) - Y.T @ Y)


def polar(X):
    U, _ = _polar(X)
    return U


def rand_skew(d, rng, scale=1.0):
    G = rng.standard_normal((d, d))
    return scale * skew(G)


def rand_SO(d, rng):
    Q, R = np.linalg.qr(rng.standard_normal((d, d)))
    Q = Q * np.sign(np.diag(R))
    if np.linalg.det(Q) < 0:
        Q[:, 0] = -Q[:, 0]
    return Q


def angles(R):
    """Principal rotation angles (|arg| of eigenvalues) of an orthogonal R, each
    eigenvalue counted once (so a plane rotation by t contributes t twice)."""
    ev = np.linalg.eigvals(R)
    return np.abs(np.angle(ev))


def dF(Q, P):
    """Frobenius geodesic distance ||log(P^T Q)||_F (requires P^T Q in SO(d) for a real log)."""
    a = angles(P.T @ Q)
    return np.sqrt(np.sum(a ** 2))


def theta_max(Q, P):
    return np.max(angles(P.T @ Q))


def nearest_signed_perm(Q):
    """Chordal (Frobenius) nearest element of B_d (all signed permutations), by Hungarian.
    Returns P, perm, and whether det P = +1."""
    d = Q.shape[0]
    r, c = linear_sum_assignment(-np.abs(Q))
    P = np.zeros((d, d))
    P[r, c] = np.sign(Q[r, c])
    P[P == 0] = 0.0
    # zero entries (sign 0) -> choose +1
    for i, j in zip(r, c):
        if P[i, j] == 0:
            P[i, j] = 1.0
    return P, c, np.linalg.det(P) > 0


def nearest_Bplus_chordal(Q):
    """Chordal nearest element of B_d^+ (det +1). If the B_d optimum has det -1 we compare
    (i) flipping the sign of its smallest |entry| and (ii) a parity-changing local move
    (best transposition of two columns with optimal signs). Exact for the cases used here
    when the B_d optimum is already in B_d^+ (always the case when Delta4<1, proved)."""
    P, c, pos = nearest_signed_perm(Q)
    if pos:
        return P
    d = Q.shape[0]
    best = None
    bestval = -np.inf
    # (i) single sign flip
    vals = np.abs(Q[np.arange(d), c])
    i = int(np.argmin(vals))
    P1 = P.copy(); P1[i, c[i]] *= -1
    v1 = np.trace(P1.T @ Q)
    best, bestval = P1, v1
    # (ii) transpositions with optimal signs (parity of perm changes, signs re-optimised)
    for a in range(d):
        for b in range(a + 1, d):
            cc = c.copy(); cc[a], cc[b] = cc[b], cc[a]
            Pn = np.zeros((d, d))
            s = np.sign(Q[np.arange(d), cc]); s[s == 0] = 1.0
            Pn[np.arange(d), cc] = s
            if np.linalg.det(Pn) < 0:
                k = int(np.argmin(np.abs(Q[np.arange(d), cc])))
                Pn[k, cc[k]] *= -1
            v = np.trace(Pn.T @ Q)
            if v > bestval:
                best, bestval = Pn, v
    return best


def geo_nearest_Bplus(Q, P0=None, iters=3):
    """Heuristic geodesic-nearest element of B_d^+ by local search (transpositions and
    pairs of sign flips) started from the chordal-nearest element of B_d^+."""
    if P0 is None:
        P0 = nearest_Bplus_chordal(Q)
    d = Q.shape[0]
    best = P0
    bestd = dF(Q, P0)
    for _ in range(iters):
        improved = False
        cands = []
        c = np.argmax(np.abs(best), axis=1)
        s = best[np.arange(d), c]
        for a in range(d):
            for b in range(a + 1, d):
                # sign pair flip
                Pn = best.copy(); Pn[a, c[a]] *= -1; Pn[b, c[b]] *= -1
                cands.append(Pn)
                # transposition keeping det: swap columns and flip one sign
                for fl in (a, b):
                    cc = c.copy(); cc[a], cc[b] = cc[b], cc[a]
                    Pn = np.zeros((d, d)); Pn[np.arange(d), cc] = s
                    Pn[fl, cc[fl]] *= -1
                    if np.linalg.det(Pn) < 0:
                        continue
                    cands.append(Pn)
                    cc2 = cc
                    Pn2 = np.zeros((d, d)); Pn2[np.arange(d), cc2] = s
                    if np.linalg.det(Pn2) > 0:
                        cands.append(Pn2)
        for Pn in cands:
            dd = dF(Q, Pn)
            if dd < bestd - 1e-14:
                best, bestd = Pn, dd
                improved = True
        if not improved:
            break
    return best, bestd


def coord_planes_rot(d, thetas):
    """Rotation by thetas[j] in coordinate planes (2j, 2j+1)."""
    A = np.zeros((d, d))
    for j, t in enumerate(thetas):
        A[2 * j + 1, 2 * j] = t
        A[2 * j, 2 * j + 1] = -t
    return expm(A), A


def regen_step(X, h, mu=8.0, m=1, dtype=np.float64):
    """One step of X_{k+1} = R_NS^m(X_k T2(A_k)), A_k = h mu skew(X_k^T X_k^{o3})."""
    d = X.shape[0]
    I = np.eye(d, dtype=dtype)
    h = dtype(h); mu = dtype(mu)
    A = h * mu * (dtype(0.5) * ((X.T @ (X * X * X)) - (X.T @ (X * X * X)).T))
    T = I + A + dtype(0.5) * (A @ A)
    Y = X @ T
    for _ in range(m):
        Y = dtype(0.5) * (Y @ (dtype(3.0) * I - Y.T @ Y))
    return Y
