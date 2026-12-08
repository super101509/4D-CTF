"""VB-6h: certified step counts (c6b recursion) to the targets s_opt = 0.533852, 0.4936 and s_exit (d = 16),
from the gate radius s0 = 0.968339 and from the equiangular 3-plane entry radius sqrt(6)*17.225 deg (one reading of s_3-pl)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
np.seterr(all='ignore')
MU = 8.0; SQ2 = np.sqrt(2.0); D = 16
S0 = SQ2 * 0.5 * np.arcsin(np.sqrt(0.960))
EPS4 = np.sqrt(D) * 4 * (1 - np.sqrt(1 - 1e-5)) * 1.00002
SEXIT = np.sqrt((0.413 - EPS4) / 2)
def gt(p): return np.cos(p) ** 3 * np.sin(p) - p * np.sin(p) ** 2
def psi(s, h):
    a = h * MU * SQ2 * s; v = a + a ** 3 / 12
    if s - v <= 0: return np.inf
    return s - h * MU * SQ2 * gt(s / SQ2) + a ** 3 / 12 + v * v / (2 * (s - v))
def off(s, h, delta):
    a = h * MU * SQ2 * s; eta = 1 - np.sqrt(1 - delta)
    return (np.pi / 2) * (2 * eta * (1 + a ** 4 / 8) / (2 - eta) + 1.2 * h * MU * (np.sqrt(D) * (1 + eta) + 3) * (1 + eta) ** 2 * eta)
def next_delta(s, h, delta):
    a = h * MU * SQ2 * s; dY = (1 + a ** 4 / 4) * delta + a ** 4 / (8 * SQ2)
    return (3 + dY) / 4 * dY * dY
def count(s0, target, policy, maxk=5000):
    s, delta, k = s0, 1e-5, 0
    while s > target and k < maxk:
        h = policy(s)
        s_new = psi(s, h) + off(s, h, delta)
        if not np.isfinite(s_new) or s_new > s0:
            return None
        delta = next_delta(s, h, delta); s = s_new; k += 1
    return k if s <= target else None
def greedy(s):
    c = [(psi(s, h) + off(s, h, 1e-5), h) for h in (0.0025, 0.020, 0.045)]
    return min(x for x in c if np.isfinite(x[0]))[1]
for tgt in (0.533852, 0.4936, SEXIT):
    print(f"certified steps from s0={S0:.6f} to s<={tgt:.6f}: h1-only: {count(S0, tgt, lambda s: 0.0025)}; greedy: {count(S0, tgt, greedy)}")
s3 = np.sqrt(6) * np.radians(17.22495)
print(f"3-plane entry radius sqrt(6)*17.22495 deg = {s3:.6f}")
for tgt in (0.533852, 0.4936, SEXIT):
    print(f"  h1-only from {s3:.4f} to {tgt:.6f}: {count(s3, tgt, lambda s: 0.0025)} steps; greedy: {count(s3, tgt, greedy)}")
