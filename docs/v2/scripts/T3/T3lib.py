"""Shared helpers for chapter 3 (saturated mem coupling Psi_R, Scheme 5A).

Conventions (same as chapter 1):
  E_disc(U) = (mu/4) (d - sum_ab U_ab^4),  grad E_disc = -mu U skew(U^T U^{o3})
  d_F(U,V)  = ||log(U^T V)||_F (bi-invariant Frobenius geodesic distance)
  torque budget eps: ||tau||_F <= eps * mu / sqrt(2)
  Gamma(s)  = 2 k(s/sqrt2),  k(phi) = cos^3 phi sin phi - phi sin^2 phi   (lock capacity)
  s_-(eps) < s_opt < s_+(eps): Gamma(s) > eps exactly on (s_-, s_+)
Nothing is written to disk.
"""
import numpy as np
from scipy.optimize import brentq, minimize_scalar

SQ2 = np.sqrt(2.0)


# ---------------------------------------------------------------- saturation map
def psi(x, R):
    """Psi_R(x) = R x / sqrt(R^2 + |x|^2) along the last axis."""
    x = np.asarray(x, float)
    n2 = np.sum(x * x, axis=-1, keepdims=True)
    return R * x / np.sqrt(R * R + n2)


def psi_inv(y, R):
    y = np.asarray(y, float)
    n2 = np.sum(y * y, axis=-1, keepdims=True)
    return R * y / np.sqrt(R * R - n2)


def dpsi(x, R):
    """Jacobian of Psi_R at a single vector x (symmetric d x d)."""
    x = np.asarray(x, float)
    s2 = R * R + x @ x
    s = np.sqrt(s2)
    return (R / s) * np.eye(len(x)) - (R / (s * s2)) * np.outer(x, x)


def dpsi_apply(x, R, v):
    """D Psi_R(x) v for batched x, v (..., d)."""
    n2 = np.sum(x * x, axis=-1, keepdims=True)
    s2 = R * R + n2
    s = np.sqrt(s2)
    xv = np.sum(x * v, axis=-1, keepdims=True)
    return (R / s) * v - (R / (s * s2)) * xv * x


# ---------------------------------------------------------------- Lie group helpers
def skew(A):
    return 0.5 * (A - np.swapaxes(A, -1, -2))


def rand_SO(d, rng):
    Q, Rm = np.linalg.qr(rng.standard_normal((d, d)))
    Q = Q * np.sign(np.diag(Rm))
    if np.linalg.det(Q) < 0:
        Q[:, 0] = -Q[:, 0]
    return Q


def rand_signed_perm_plus(d, rng):
    P = np.zeros((d, d))
    perm = rng.permutation(d)
    sg = rng.choice([-1.0, 1.0], d)
    P[perm, np.arange(d)] = sg
    if np.linalg.det(P) < 0:
        P[:, 0] = -P[:, 0]
    return P


def expm_skew(A):
    """exp of (batched) real skew matrices via eigendecomposition of the Hermitian iA."""
    A = np.asarray(A, float)
    w, V = np.linalg.eigh(1j * A)          # iA Hermitian, eigenvalues w real, A = -i V diag(w) V^H
    E = np.exp(-1j * w)
    out = (V * E[..., None, :]) @ np.conj(np.swapaxes(V, -1, -2))
    return out.real


def rot_angles(U):
    """principal arguments of eigenvalues of orthogonal U (batched)."""
    ev = np.linalg.eigvals(U)
    return np.angle(ev)


def dF(U, V):
    """bi-invariant geodesic distance ||log(U^T V)||_F (batched)."""
    M = np.swapaxes(U, -1, -2) @ V
    a = rot_angles(M)
    return np.sqrt(np.sum(a * a, axis=-1))


def grad_disc(U, mu):
    """Riemannian gradient of (mu/4)(d - sum U^4) on SO(d) (batched)."""
    return -mu * U @ skew(np.swapaxes(U, -1, -2) @ U ** 3)


def delta4(U):
    d = U.shape[-1]
    return d - np.sum(U ** 4, axis=(-2, -1))


def nearest_crystal(U):
    """signed permutation (det +1 not enforced) maximising tr(P^T U) via column argmax when unique;
    falls back to Hungarian assignment."""
    from scipy.optimize import linear_sum_assignment
    d = U.shape[0]
    r, c = linear_sum_assignment(-np.abs(U))
    P = np.zeros((d, d))
    P[r, c] = np.sign(U[r, c])
    return P


def polar_SO(X):
    u, s, vt = np.linalg.svd(X)
    return u @ vt


# ---------------------------------------------------------------- lock constants (chapter 1)
def kfun(phi):
    return np.cos(phi) ** 3 * np.sin(phi) - phi * np.sin(phi) ** 2


def Gamma(s):
    return 2.0 * kfun(np.asarray(s, float) / SQ2)


def _kprime(phi):
    return (np.cos(phi) ** 4 - 3 * np.cos(phi) ** 2 * np.sin(phi) ** 2
            - np.sin(phi) ** 2 - 2 * phi * np.sin(phi) * np.cos(phi))


PHI_OPT = brentq(_kprime, 0.2, 0.6, xtol=1e-15)
S_OPT = SQ2 * PHI_OPT
EPS_PROV = 2.0 * kfun(PHI_OPT)
PHI_CRIT = brentq(kfun, 0.5, np.pi / 4, xtol=1e-15)
S_CRIT = SQ2 * PHI_CRIT


def s_minus(eps):
    if eps <= 0:
        return 0.0
    return brentq(lambda s: Gamma(s) - eps, 1e-300, S_OPT, xtol=1e-15)


def s_plus(eps):
    if eps <= 0:
        return S_CRIT
    return brentq(lambda s: Gamma(s) - eps, S_OPT, S_CRIT, xtol=1e-15)


# ---------------------------------------------------------------- rank-one saturated coupling
def torque_rank1(U, a, b, kappa):
    """Riemannian gradient in U of (kappa/2)|a - U b|^2 (a, b already saturated). Returns (grad, norm)."""
    G = -kappa * U @ skew(U.T @ np.outer(a, b))
    return G, np.linalg.norm(G)


def pyramid_coords(L):
    """list of levels; level z has an (L/2^z) x (L/2^z) grid of nodes. returns dict with index maps."""
    levels = []
    off = 0
    z = 0
    n = L
    while n >= 1:
        idx = off + np.arange(n * n).reshape(n, n)
        levels.append(idx)
        off += n * n
        if n == 1:
            break
        n //= 2
        z += 1
    return levels, off


if __name__ == "__main__":
    print("PHI_OPT", PHI_OPT, "S_OPT", S_OPT, "EPS_PROV", EPS_PROV, "S_CRIT", S_CRIT)
    print("s_-(0.0125)", s_minus(0.0125), "s_+(0.0125)", s_plus(0.0125))
