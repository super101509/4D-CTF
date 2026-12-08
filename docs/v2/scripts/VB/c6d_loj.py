"""VB-6d: Delta4-Lojasiewicz ratio  rho(U) = 2 ||skew(U^T U^{o3})||_F^2 / (Delta4 (1 - Delta4))  on {Delta4 < 1}.
rho = 1 on every coordinate-plane rotation. If rho >= 1 everywhere on the basin, then along the gradient flow
dDelta4/dt = -4 mu ||skew||^2 <= -2 mu Delta4 (1-Delta4), so every start is at least as fast as the coordinate plane.
Tests: (1) local perturbations of coordinate planes on fixed Delta4 level sets; (2) random level-set samples;
(3) Nelder-Mead minimisation (d=4,6) from many starts."""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm, logm
from scipy.optimize import brentq, minimize
from vb_lib import *

rng = np.random.default_rng(8)
t0 = time.time()

def level_point(B, D):
    """first crossing of Delta4 = D along exp(cB), B unit skew"""
    prev = 0.0
    for c in np.linspace(0.02, 3.0, 150):
        if delta4(expm(c * B)) >= D:
            cc = brentq(lambda t: delta4(expm(t * B)) - D, prev, c, xtol=1e-14)
            return expm(cc * B)
        prev = c
    return None

def rho(U):
    D = delta4(U)
    S = skew(U.T @ (U ** 3))
    return 2 * np.sum(S * S) / (D * (1 - D))

print("=== (1) local perturbations of a coordinate plane, re-projected to the level set ===")
for d in (4, 6, 8):
    for D in (0.413, 0.7, 0.96):
        Bc = np.zeros((d, d)); Bc[1, 0] = 1; Bc[0, 1] = -1; Bc /= SQ2
        mins = []
        for eps in (1e-3, 1e-2, 5e-2, 0.2):
            m = np.inf
            for _ in range(150):
                W = rand_skew(d, rng); W /= np.linalg.norm(W)
                B = Bc + eps * W; B /= np.linalg.norm(B)
                U = level_point(B, D)
                if U is not None:
                    m = min(m, rho(U))
            mins.append(m)
        print(f"  d={d} Delta4={D}: min rho over perturbations eps=1e-3,1e-2,5e-2,0.2: {[f'{x:.9f}' for x in mins]}")
print(f"  [{time.time()-t0:.0f}s]")

print("=== (2) random level-set samples ===")
for d in (3, 4, 6, 8, 12, 16):
    m = np.inf
    for _ in range(600 if d <= 8 else 250):
        kind = rng.integers(0, 3)
        if kind == 0:
            B = rand_skew(d, rng)
        elif kind == 1:
            V = rand_SO(d, rng); B = np.outer(V[:, 1], V[:, 0]) - np.outer(V[:, 0], V[:, 1])
        else:
            B = np.zeros((d, d)); p, q = rng.choice(d, 2, replace=False); B[q, p] = 1; B[p, q] = -1
            B = B + rng.uniform(0, 0.6) * rand_skew(d, rng) / np.sqrt(d)
        B /= np.linalg.norm(B)
        for D in (0.413, 0.6, 0.8, 0.96):
            U = level_point(B, D)
            if U is not None:
                m = min(m, rho(U))
    print(f"  d={d:2d}: min rho over random level-set samples = {m:.9f}   [{time.time()-t0:.0f}s]")

print("=== (3) Nelder-Mead minimisation of rho on level sets ===")
def f(x, d, D):
    iu = np.triu_indices(d, 1)
    B = np.zeros((d, d)); B[iu] = x; B = B - B.T; B /= np.linalg.norm(B)
    U = level_point(B, D)
    return 10.0 if U is None else rho(U)
for d in (4, 6):
    for D in (0.413, 0.8, 0.96):
        best = np.inf
        for r in range(8):
            res = minimize(f, rng.standard_normal(d * (d - 1) // 2), args=(d, D), method='Nelder-Mead',
                           options={'maxiter': 3000, 'xatol': 1e-9, 'fatol': 1e-12, 'adaptive': True})
            best = min(best, res.fun)
        print(f"  d={d} Delta4={D}: min rho (8 NM restarts) = {best:.9f}   [{time.time()-t0:.0f}s]")
