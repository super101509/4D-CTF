"""Shared helpers for chapter 7 scripts (no I/O, no side effects)."""
import numpy as np


def skew(X):
    return 0.5 * (X - X.T)


def sym(X):
    return 0.5 * (X + X.T)


def rand_so(d, rng):
    """Haar-random element of SO(d)."""
    A = rng.standard_normal((d, d))
    Q, R = np.linalg.qr(A)
    Q = Q * np.sign(np.diag(R))
    if np.linalg.det(Q) < 0:
        Q[:, 0] = -Q[:, 0]
    return Q


def cayley(Om):
    """Cayley map of a skew matrix: (I - Om/2)^{-1}(I + Om/2), exactly orthogonal."""
    d = Om.shape[0]
    I = np.eye(d)
    return np.linalg.solve(I - 0.5 * Om, I + 0.5 * Om)


def t2_ns(U, Om, m=1):
    """v2.0 T2+NS update: Y = U (I + A + A^2/2), then m Newton-Schulz sweeps."""
    d = Om.shape[0]
    I = np.eye(d)
    Y = U @ (I + Om + 0.5 * Om @ Om)
    for _ in range(m):
        Y = 0.5 * Y @ (3 * I - Y.T @ Y)
    return Y


def psi_sat(phi, R):
    """Omnidirectional saturation Psi_R(phi) = R phi / sqrt(R^2 + |phi|^2)."""
    return R * phi / np.sqrt(R * R + phi @ phi)


def orth_defect(X):
    d = X.shape[0]
    return np.linalg.norm(X.T @ X - np.eye(d))
