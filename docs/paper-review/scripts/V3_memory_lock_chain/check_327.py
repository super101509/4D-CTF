"""Adversarial check of inequality (3.27) of the paper:
   inf_{Omega in so(d), ||Omega||_F = s*} < grad V_disc(exp(Omega)), exp(Omega) Omega/s* >_F  >=  mu/(2 sqrt 2)
with s* = pi/(4 sqrt 2), V_disc(U) = mu/4 (d - sum U_ab^4), mu = 1.
grad V_disc(U) = -mu U skew(M), M = U^T U^{o3}  (Lemma 3.12).
Radial derivative equals d/ds V(exp(s Omega_hat)) at s = s*.
"""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
import sys

SSTAR = np.pi / (4 * np.sqrt(2))
TARGET = 1 / (2 * np.sqrt(2))


def skew(X):
    return 0.5 * (X - X.T)


def vec2skew(x, d):
    A = np.zeros((d, d))
    iu = np.triu_indices(d, 1)
    A[iu] = x
    return A - A.T


def radial(x, d):
    A = vec2skew(x, d)
    n = np.linalg.norm(A)
    Oh = A / n
    U = expm(SSTAR * Oh)
    M = U.T @ (U ** 3)
    G = -U @ skew(M)          # grad V (mu=1)
    return np.sum(G * (U @ Oh))   # Frobenius inner product


def radial_fd(x, d, h=1e-6):
    # independent finite-difference check d/ds V(exp(s Oh)) at s*
    A = vec2skew(x, d)
    Oh = A / np.linalg.norm(A)
    V = lambda s: 0.25 * (d - np.sum(expm(s * Oh) ** 4))
    return (V(SSTAR + h) - V(SSTAR - h)) / (2 * h)


rng = np.random.default_rng(12345)
for d in [3, 4, 5, 6, 7, 8]:
    m = d * (d - 1) // 2
    # coordinate plane value
    x = np.zeros(m); x[0] = 1.0
    coord = radial(x, d)
    # random sampling
    vals = []
    for _ in range(2000):
        x = rng.standard_normal(m)
        vals.append(radial(x, d))
    vals = np.array(vals)
    # adversarial local minimisation from many random starts
    best = np.inf; bestx = None
    nstart = 60 if d <= 6 else 30
    for k in range(nstart):
        x0 = rng.standard_normal(m)
        res = minimize(radial, x0, args=(d,), method='L-BFGS-B', options={'maxiter': 500})
        if res.fun < best:
            best = res.fun; bestx = res.x
    A = vec2skew(bestx, d); A /= np.linalg.norm(A)
    ev = np.sort(np.abs(np.linalg.eigvals(A).imag))[::-1]
    print(f"d={d}: coord-plane={coord:.6f} (target {TARGET:.6f}), FD check={radial_fd(np.eye(1, m, 0).ravel(), d):.6f}; "
          f"random min={vals.min():.6f}; adversarial min={best:.8f}; margin={best-TARGET:+.2e}; "
          f"top |eig| of minimiser={np.round(ev[:4],4)}")
    sys.stdout.flush()
