"""VB-7: Sec.10.2 item 4: zero-oracle entry gate admits at most 17.23 deg per plane on an equiangular 3-plane rotation
(14.66 deg on a 4-plane, d_m = 8). Reproduce, check the 'at most' over all frames, compare with s_crit."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize, brentq
from vb_lib import *

rng = np.random.default_rng(5)
phi_crit = brentq(lambda p: np.cos(p) ** 3 - p * np.sin(p), 0.5, 0.8)
s_crit = SQ2 * phi_crit
print(f"s_crit = {s_crit:.6f}")
for k in (1, 2, 3, 4, 8):
    for name, thr in (("0.960", 0.960), ("0.960-eps4(d=8)", 0.960 - np.sqrt(8) * 4 * (1 - np.sqrt(1 - 1e-5))),
                      ("0.960-eps4(d=16)", 0.960 - 4 * 4 * (1 - np.sqrt(1 - 1e-5)))):
        if thr / k > 1:
            continue
        th = 0.5 * np.arcsin(np.sqrt(thr / k))
        print(f"k={k} planes, threshold {name:17s}: theta_max/plane = {np.degrees(th):.5f} deg; d_F = sqrt(2k)theta = {np.sqrt(2*k)*th:.6f}; "
              f"oracle s_crit per plane = {np.degrees(s_crit/np.sqrt(2*k)):.5f} deg (ratio {th/(s_crit/np.sqrt(2*k)):.4f})")

print("=== is the coordinate frame the most permissive? min over frames of Delta4(V blockdiag(R(t)^k) V^T) vs k sin^2(2t) ===")
def frame_min(d, k, t, restarts=6):
    D = np.zeros((d, d))
    for j in range(k):
        D[2*j+1, 2*j] = t; D[2*j, 2*j+1] = -t
    best = np.inf
    iu = np.triu_indices(d, 1)
    def f(x):
        W = np.zeros((d, d)); W[iu] = x; W = W - W.T
        V = expm(W)
        return delta4(V @ expm(D) @ V.T)
    for r in range(restarts):
        res = minimize(f, rng.standard_normal(len(iu[0])) * 0.5, method='Powell', options={'maxiter': 20000, 'xtol': 1e-10, 'ftol': 1e-14})
        best = min(best, res.fun)
    return best
for d, k in ((6, 3), (8, 3), (8, 4)):
    t = 0.5 * np.arcsin(np.sqrt(0.96 / k))
    m = frame_min(d, k, t)
    print(f"d={d} k={k} t={np.degrees(t):.4f} deg: min over frames Delta4 = {m:.10f}; coordinate value k sin^2(2t) = {k*np.sin(2*t)**2:.10f}")
print("Proof: Delta4(Q) >= sum_j sin^2(2 theta_j) whenever theta_max <= arccos(1/sqrt6) (65.9 deg) -> equality iff coordinate planes.")
