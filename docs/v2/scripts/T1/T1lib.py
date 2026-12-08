"""Shared helpers for chapter 1 (memory lock, all-direction radial bound, Delta4 bounds).

Conventions (identical to chapter 2's t2lib.py where they overlap):
  E_disc(U) = (mu/4) * Delta4(U),  Delta4(U) = d - sum_ab U_ab^4         (l4 crystal potential)
  metric    = Frobenius <X,Y> = tr(X^T Y) on T_U SO(d) = U so(d)         (bi-invariant)
  d_F(U,V)  = || log(U^T V) ||_F (principal log) = sqrt(sum_j arg(lambda_j)^2), lambda_j = eig(U^T V)
  single coordinate-plane rotation by angle phi  <->  d_F = sqrt(2) * phi
  grad E_disc(U) = -mu U skew(U^T U^{o3})
  R(s; Om)  = mu^{-1} d/ds E_disc(exp(s Om)),  ||Om||_F = 1           (radial restoring force)
  g(phi)    = sqrt2 (cos^3 phi sin phi - phi sin^2 phi)                 (Theorem 1.5: R >= g)
  Gam(s)    = sqrt2 g(s/sqrt2)                                          (lock capacity, max = eps_prov)
All functions use mu = 1 unless stated.
"""
import numpy as np
from scipy.linalg import expm, expm_frechet

SQ2 = np.sqrt(2.0)


# ------------------------------------------------------------------ scalar profiles
def k_fun(phi):
    return np.cos(phi) ** 3 * np.sin(phi) - phi * np.sin(phi) ** 2


def g(phi):
    return SQ2 * k_fun(phi)


def Gam(s):
    return SQ2 * g(s / SQ2)


def R_coord(phi):
    """exact radial force on a coordinate-plane geodesic, as a function of phi = s/sqrt2."""
    return np.sin(4 * phi) / (2 * SQ2)


def H_lb(phi):
    """Proposition 1.9 lower bound on lambda_min(Hess E_disc)/mu at d_F(U,P) <= sqrt2 phi (phi <= pi/4):
    cos phi - (3/2) sin^2(2 phi) - phi sqrt((9(1 - cos phi) + 2 sin^4 phi)/2)."""
    c, sn = np.cos(phi), np.sin(phi)
    return c - 1.5 * np.sin(2 * phi) ** 2 - phi * np.sqrt((9 * (1 - c) + 2 * sn ** 4) / 2)


# ------------------------------------------------------------------ matrix helpers
def skew(X):
    return 0.5 * (X - X.T)


def vec2skew(x, d):
    A = np.zeros((d, d))
    iu = np.triu_indices(d, 1)
    A[iu] = x
    return A - A.T


def skew2vec(A):
    d = A.shape[0]
    return A[np.triu_indices(d, 1)].copy()


def grad_to_vec(Gx):
    """gradient w.r.t. upper-triangular parameters x of X = vec2skew(x)."""
    d = Gx.shape[0]
    iu = np.triu_indices(d, 1)
    return Gx[iu] - Gx.T[iu]


def unit(A):
    return A / np.linalg.norm(A)


def coord_plane(d, p=0, q=1):
    J = np.zeros((d, d))
    J[q, p] = 1.0
    J[p, q] = -1.0
    return J / SQ2


def rand_skew(rng, d, kind="gauss"):
    """unit-Frobenius skew matrix of several types."""
    if kind == "gauss":
        A = rng.standard_normal((d, d))
        A = A - A.T
    elif kind == "planes":  # few oblique planes with random weights
        Q, _ = np.linalg.qr(rng.standard_normal((d, d)))
        A = np.zeros((d, d))
        m = int(rng.integers(1, d // 2 + 1))
        for k in range(m):
            u, v = Q[:, 2 * k], Q[:, 2 * k + 1]
            A += rng.uniform(0.05, 1.0) * (np.outer(v, u) - np.outer(u, v))
    elif kind == "equal":  # equal-angle oblique planes
        Q, _ = np.linalg.qr(rng.standard_normal((d, d)))
        A = np.zeros((d, d))
        m = int(rng.integers(1, d // 2 + 1))
        for k in range(m):
            u, v = Q[:, 2 * k], Q[:, 2 * k + 1]
            A += np.outer(v, u) - np.outer(u, v)
    elif kind == "near_coord":  # small perturbation of a coordinate plane
        A = coord_plane(d) * SQ2 + 0.05 * rng.standard_normal((d, d))
        A = A - A.T
    elif kind == "coord_multi":  # disjoint coordinate planes with random weights
        perm = rng.permutation(d)
        A = np.zeros((d, d))
        m = int(rng.integers(1, d // 2 + 1))
        for k in range(m):
            p, q = perm[2 * k], perm[2 * k + 1]
            w = rng.uniform(0.05, 1.0)
            A[q, p] += w
            A[p, q] -= w
    else:
        raise ValueError(kind)
    return unit(A)


def rand_SO(rng, d):
    Q, Rr = np.linalg.qr(rng.standard_normal((d, d)))
    Q = Q @ np.diag(np.sign(np.diag(Rr)))
    if np.linalg.det(Q) < 0:
        Q[:, 0] *= -1
    return Q


def rand_signed_perm(rng, d, det=+1):
    P = np.eye(d)[:, rng.permutation(d)] * rng.choice([-1.0, 1.0], size=d)
    if np.linalg.det(P) * det < 0:
        P[:, 0] *= -1
    return P


def dF(U, V=None):
    """geodesic distance d_F(U, V) on SO(d) (Frobenius bi-invariant metric)."""
    M = U if V is None else U.T @ V
    lam = np.linalg.eigvals(M)
    return float(np.sqrt(np.sum(np.angle(lam) ** 2)))


def rot_angles(M):
    """principal rotation angles phi_k in [0, pi] of M in SO(d) (one per plane)."""
    lam = np.linalg.eigvals(M)
    ang = np.sort(np.abs(np.angle(lam)))[::-1]
    # each plane appears twice (e^{+-i phi}); take every second of the nonzero ones
    return ang[0::2][: len(ang) // 2]


def delta4(X):
    return X.shape[0] - np.sum(X ** 4)


# ------------------------------------------------------------------ radial force and gradients
def radial(Om, s):
    """R(s; Om) = -sum_ab U_ab^3 (Om U)_ab with U = exp(s Om), Om unit (mu = 1)."""
    U = expm(s * Om)
    return -np.sum(U ** 3 * (Om @ U))


def radial_and_grad_x(x, d, s):
    """value and gradient w.r.t. x of R(s; X/||X||), X = vec2skew(x)."""
    X = vec2skew(x, d)
    n = np.linalg.norm(X)
    Om = X / n
    U, _ = expm_frechet(s * Om, np.zeros((d, d)))
    OU = Om @ U
    U3 = U ** 3
    val = -np.sum(U3 * OU)
    C = 3 * U ** 2 * OU + Om.T @ U3
    _, LC = expm_frechet(s * Om.T, C)
    G = -s * LC - U3 @ U.T
    Gx = (G - Om * np.sum(Om * G)) / n
    return val, grad_to_vec(Gx)


def delta4_and_grad_x(x, d, s):
    """value and gradient w.r.t. x of Delta4(exp(s X/||X||))."""
    X = vec2skew(x, d)
    n = np.linalg.norm(X)
    Om = X / n
    U = expm(s * Om)
    val = d - np.sum(U ** 4)
    _, L = expm_frechet(s * Om.T, U ** 3)
    G = -4 * s * L
    Gx = (G - Om * np.sum(Om * G)) / n
    return val, grad_to_vec(Gx)


def proof_terms(Om, s):
    """intermediate quantities of the proof of Theorem 1.5 (mu = 1)."""
    U = expm(s * Om)
    OU = Om @ U
    dg = np.diag(U)
    T1 = -np.sum(dg ** 3 * np.diag(OU))
    T2 = -(np.sum(U ** 3 * OU) - np.sum(dg ** 3 * np.diag(OU)))
    sigma = np.linalg.norm(Om, axis=0)  # sigma_b = |Om e_b|
    off = np.sqrt(np.maximum(np.sum(U ** 2, axis=0) - dg ** 2, 0.0))
    alpha = np.arctan2(off, dg)  # = arccos(q_bb), numerically stable near 0
    return dict(U=U, T1=T1, T2=T2, sigma=sigma, alpha=alpha, diag=dg)


# ------------------------------------------------------------------ Hessian of E_disc (mu = 1)
def so_basis(d):
    B = []
    for p in range(d):
        for q in range(p + 1, d):
            E = np.zeros((d, d))
            E[p, q] = 1.0
            E[q, p] = -1.0
            B.append(E / SQ2)
    return B


def hess_matrix(U, B=None):
    """matrix of Hess E_disc(U)[U A, U B] in an orthonormal basis of so(d) (mu = 1)."""
    d = U.shape[0]
    if B is None:
        B = so_basis(d)
    UB = [U @ b for b in B]
    U2, U3 = U ** 2, U ** 3
    n = len(B)
    H = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            t1 = 3 * np.sum(U2 * UB[i] * UB[j])
            t2 = 0.5 * np.sum(U3 * (U @ (B[i] @ B[j] + B[j] @ B[i])))
            H[i, j] = H[j, i] = -(t1 + t2)
    return H


def hess_min(U, B=None):
    return float(np.linalg.eigvalsh(hess_matrix(U, B))[0])


# ------------------------------------------------------------------ coupled link energy (frozen matter)
def coupled_grad(U, x, y, kappa, mu=1.0):
    """Riemannian gradient of E = E_disc + (kappa/2)||x - U y||^2 (as U * skew matrix)."""
    M = U.T @ U ** 3
    gV = -mu * U @ skew(M)
    gS = -kappa * U @ skew(U.T @ np.outer(x, y))
    return gV + gS


def coupled_energy(U, x, y, kappa, mu=1.0):
    return mu / 4 * delta4(U) + kappa / 2 * np.sum((x - U @ y) ** 2)
