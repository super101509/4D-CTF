"""VB-6f: check ||skew(Q^T Q^{o3})||_F <= ||Q^{o3} - Q||_F <= sqrt(Delta4(Q)) (used for ||A_k|| <= h mu sqrt2 s in VB-6b)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
from vb_lib import *
rng = np.random.default_rng(3)
w1 = 0; w2 = 0
for d in range(3, 17):
    for _ in range(400):
        Q = expm(rand_skew(d, rng, rng.uniform(0.05, 2.0) / np.sqrt(d))) if rng.random() < 0.7 else rand_SO(d, rng)
        g = np.linalg.norm(skew(Q.T @ Q ** 3))
        w1 = max(w1, g / np.linalg.norm(Q ** 3 - Q))
        w2 = max(w2, np.linalg.norm(Q ** 3 - Q) / np.sqrt(delta4(Q)))
def f(x, d):
    iu = np.triu_indices(d, 1); A = np.zeros((d, d)); A[iu] = x; A = A - A.T
    Q = expm(A); D = delta4(Q)
    return -np.linalg.norm(skew(Q.T @ Q ** 3)) / np.sqrt(D) if D > 1e-12 else 0.0
adv = 0
for d in (3, 4, 6, 8):
    for r in range(6):
        res = minimize(f, rng.standard_normal(d * (d - 1) // 2) * 0.5, args=(d,), method='Powell', options={'maxiter': 20000})
        adv = max(adv, -res.fun)
print(f"random: max ||skew||/||Q^o3-Q|| = {w1:.6f}, max ||Q^o3-Q||/sqrt(Delta4) = {w2:.6f}; adversarial max ||skew||/sqrt(Delta4) = {adv:.6f} (<=1)")
