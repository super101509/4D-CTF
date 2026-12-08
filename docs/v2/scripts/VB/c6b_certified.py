"""VB-6b: an independent certified (worst-case) step count for X_{k+1} = R_NS(X_k T2(A_k)), mu = 8.

One-step bound for s_k = d_F(Q_k, P0), Q_k = polar(X_k):
  s_{k+1} <= psi_h(s_k) + off_k,
  psi_h(s) = s - h F_min(s) + a^3/12 + v^2 / (2 (s - v)),
    F_min(s) = mu sqrt2 (cos^3 p sin p - p sin^2 p), p = s/sqrt2      [Sec.4.1 force bound; proof sketch checked]
    a = h mu sqrt2 s  >= ||A_k||_F   (||skew(Q^T Q^{o3})||_F <= ||Q^{o3}-Q||_F <= sqrt(Delta4) <= sqrt2 s)
    a^3/12 >= ||Delta2(A)-A||_F      (global cubic bound, VB-1)
    v = a + a^3/12 >= ||Delta2(A)||_F
    v^2/(2(s-v))                      (Hessian comparison: Hess s <= (1/s)(g - ds^2) on SO(d), sec >= 0)
  off_k = (pi/2) [ 2 eta_k (1 + a^4/8)/(2 - eta_k) + 1.2 h mu (sqrt(d)(1+eta_k) + 3)(1+eta_k)^2 eta_k ]
          (polar-factor perturbation 2||dA||/(s_n+s_n'), generator deviation; chord->geodesic factor pi/2)
  eta_k = 1 - sqrt(1 - delta_k),  delta_{k+1} <= ((3+dY)/4) dY^2,  dY = (1 + a^4/4) delta_k + a^4/(8 sqrt2),  delta_0 = 1e-5
Start s_0 = 0.968339 (entry gate, Lemma B.2), exit when s <= s_exit = sqrt((0.413 - eps4)/2) (d = 16).
psi_h must be nondecreasing for the induction; checked on a grid.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
np.seterr(all='ignore')

MU = 8.0
SQ2 = np.sqrt(2.0)
D = 16
S0 = SQ2 * 0.5 * np.arcsin(np.sqrt(0.960))
EPS4 = np.sqrt(D) * 4 * (1 - np.sqrt(1 - 1e-5)) * 1.00002
SEXIT = np.sqrt((0.413 - EPS4) / 2)

def gt(p):
    return np.cos(p) ** 3 * np.sin(p) - p * np.sin(p) ** 2

def psi(s, h):
    a = h * MU * SQ2 * s
    v = a + a ** 3 / 12
    if s - v <= 0:
        return np.inf
    return s - h * MU * SQ2 * gt(s / SQ2) + a ** 3 / 12 + v * v / (2 * (s - v))

def off(s, h, delta):
    a = h * MU * SQ2 * s
    eta = 1 - np.sqrt(1 - delta)
    return (np.pi / 2) * (2 * eta * (1 + a ** 4 / 8) / (2 - eta) + 1.2 * h * MU * (np.sqrt(D) * (1 + eta) + 3) * (1 + eta) ** 2 * eta)

def next_delta(s, h, delta):
    a = h * MU * SQ2 * s
    dY = (1 + a ** 4 / 4) * delta + a ** 4 / (8 * SQ2)
    return (3 + dY) / 4 * dY * dY

# monotonicity of psi_h on [0.3, 1.0]
grid = np.linspace(0.05, 1.0, 20001)
for h in (0.0025, 0.020, 0.035, 0.045):
    vals = np.array([psi(s, h) for s in grid])
    print(f"h={h}: psi_h nondecreasing on [0.05,1]: {np.all(np.diff(vals) >= 0)}; contraction psi(s)<s on "
          f"[{SEXIT:.4f},{S0:.4f}]: {np.all([psi(s, h) < s for s in np.linspace(SEXIT, S0, 2001)])}; "
          f"min progress s-psi on that range = {min(s - psi(s, h) for s in np.linspace(SEXIT, S0, 2001)):+.3e}")

def run(policy, maxk=5000, verbose=False):
    s, delta, k = S0, 1e-5, 0
    used = []
    while s > SEXIT and k < maxk:
        h = policy(k, s)
        if h is None:
            return None, used
        s_new = psi(s, h) + off(s, h, delta)
        if not np.isfinite(s_new) or s_new > S0:      # bound lost (left the certified region): failure
            return None, used
        delta = next_delta(s, h, delta)
        s = s_new; k += 1; used.append(h)
    if s > SEXIT:
        return None, used
    return k, used

def greedy(k, s):
    cands = [(psi(s, h) + off(s, h, 1e-5), h) for h in (0.0025, 0.020, 0.045)]
    cands = [c for c in cands if np.isfinite(c[0])]
    return min(cands)[1]

for name, pol in [("h1 = 0.0025 only", lambda k, s: 0.0025),
                  ("h2 = 0.020 only", lambda k, s: 0.020),
                  ("h3 = 0.045 only", lambda k, s: 0.045),
                  ("greedy over {0.0025,0.020,0.045}", greedy),
                  ("outline schedule 241 x h1, 58 x h2, 10 x h3", lambda k, s: 0.0025 if k < 241 else (0.020 if k < 299 else (0.045 if k < 309 else None))),
                  ("outline schedule 241 x h1, 58 x h2, 9 x 0.035", lambda k, s: 0.0025 if k < 241 else (0.020 if k < 299 else (0.035 if k < 308 else None)))]:
    k, used = run(pol)
    if k is None:
        print(f"{name:45s}: certified exit NOT reached")
        continue
    from collections import Counter
    c = Counter(used)
    print(f"{name:45s}: certified exit after {k} steps  (shell usage {dict(sorted(c.items()))})")
# where the certified bound sits after the outline's shell-1 budget
s, delta = S0, 1e-5
for k in range(241):
    s, delta = psi(s, 0.0025) + off(s, 0.0025, delta), next_delta(s, 0.0025, delta)
print(f"certified s after 241 steps of h1: {s:.6f}  (s_exit = {SEXIT:.6f}, s_opt = 0.533852)")
# best single h (scan)
best = None
for h in np.linspace(0.001, 0.06, 591):
    k, used = run(lambda kk, ss, h=h: h, maxk=3000)
    if k is not None and (best is None or k < best[0]):
        best = (k, h)
print(f"best constant h for the certified recursion: h = {best[1]:.4f} -> {best[0]} steps")
print(f"S0 = {S0:.6f}, SEXIT = {SEXIT:.6f}, EPS4 = {EPS4:.3e}")
