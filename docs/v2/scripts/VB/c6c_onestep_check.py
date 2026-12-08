"""VB-6c: numerical sanity check of the one-step inequality used in c6b:
   s(Q_{k+1}) <= psi_h(s(Q_k)) for the actual scheme step from an orthogonal Q_k (polar factor of R_NS(Q T2(A))),
   and of the second-order (Hessian comparison) term s(Q e^V) - s - <A_hat, V> <= ||V||^2/(2(s-||V||))."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm
from vb_lib import *
np.seterr(all='ignore')
MU = 8.0
def gt(p): return np.cos(p) ** 3 * np.sin(p) - p * np.sin(p) ** 2
def psi(s, h):
    a = h * MU * SQ2 * s; v = a + a ** 3 / 12
    return s - h * MU * SQ2 * gt(s / SQ2) + a ** 3 / 12 + v * v / (2 * (s - v))
rng = np.random.default_rng(77)
worst_ratio = -np.inf; worst_h = -np.inf; n = 0
for d in (3, 4, 6, 8, 16):
    for _ in range(3000 if d < 16 else 800):
        B = rand_skew(d, rng); B /= np.linalg.norm(B)
        if rng.random() < 0.3:   # near coordinate planes
            B = np.zeros((d, d)); B[1, 0] = 1; B[0, 1] = -1; B += 0.2 * rng.random() * rand_skew(d, rng) / d; B /= np.linalg.norm(B)
        s = rng.uniform(0.3, 0.968339)
        Q = expm(s * B)
        if dF(Q, np.eye(d)) < s - 1e-9:   # principal log differs (should not happen for s<pi)
            continue
        for h in (0.0025, 0.02, 0.045):
            X1 = regen_step(Q, h)
            Q1 = polar(X1)
            s1 = dF(Q1, np.eye(d))
            bound = psi(s, h)
            if np.isfinite(bound):
                worst_ratio = max(worst_ratio, s1 - bound)
            # Hessian-comparison term alone, with V = log(Q^T Q1)
            V = np.real(__import__('scipy.linalg', fromlist=['logm']).logm(Q.T @ Q1))
            Ahat = np.real(__import__('scipy.linalg', fromlist=['logm']).logm(Q)) / s
            lin = s + np.sum(Ahat * V)
            nv = np.linalg.norm(V)
            if s - nv > 0:
                worst_h = max(worst_h, (s1 - lin) - nv * nv / (2 * (s - nv)))
            n += 1
print(f"{n} (Q,h) trials: max [s(Q_{{k+1}}) - psi_h(s_k)] = {worst_ratio:+.3e} (must be <= 0); "
      f"max [second-order remainder - ||V||^2/(2(s-||V||))] = {worst_h:+.3e} (must be <= 0)")
