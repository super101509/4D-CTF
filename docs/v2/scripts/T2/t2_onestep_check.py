"""Chapter 2, Proposition 2.11 check: the one-step certificate  s_{k+1} <= S_{k+1}(s_k, Delta4_k, defects, h)
on real T2+NS steps (FP64), random + adversarial (Nelder-Mead maximisation of the violation).

Also checks the intermediate 'ideal geodesic step' inequality with the actual R and ||grad E||:
   d_F(Q exp(A_hat), I) <= sqrt(s^2 - 2 h mu s R + h^2 ||grad E||^2).
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
from t2lib import (SQ2, gs, skew, sym, Delta4, gradE, dF_I, log_orth, polar, rand_skew, vec2skew,
                   t2ns_step, radial_R, constants)

C = constants()
MU = 8.0
rng = np.random.default_rng(7)


def ns_defect(dF, dop, m):
    for _ in range(m):
        dF, dop = 0.25 * dF * dop * (3 + dop), 0.25 * dop * dop * (3 + dop)
    return dF, dop


def step_bound(S, D, dl, dl2, h, mu=MU, Rlow=gs, m=1):
    """identical to t2_certificate.step_bound (copied to keep the check self-contained)."""
    f = dl / (1 + np.sqrt(1 - dl2))
    e = dl2 / (1 + np.sqrt(1 - dl2))
    M = np.sqrt(1 + dl2)
    gmin = min(S * S, D / 2)
    a = h * mu * np.sqrt(gmin)
    o = 4 * h * mu * M ** 3 * f
    nA = a + o
    th = nA / SQ2
    T2op = np.sqrt(1 + th ** 4 / 4)
    t = nA ** 3 / 12
    p = (f / e) * (-np.log1p(-e * T2op)) if e > 0 else f * T2op
    ideal = np.sqrt(max(S * S - 2 * h * mu * S * Rlow(S) + h * h * mu * mu * gmin, 0.0))
    return ideal + t + o + p


def make_state(Om_hat, s, pert=None, dl=0.0):
    Q = expm(s * Om_hat)
    if pert is None or dl == 0.0:
        return Q
    d = Q.shape[0]
    S = sym(pert)
    S = S / np.linalg.norm(S)
    # X = Q (I + c S) with ||X^T X - I||_F ~ dl  (2c ~ dl)
    return Q @ (np.eye(d) + 0.5 * dl * S)


def one_step(X, h):
    Q = polar(X)
    s0 = dF_I(Q)
    D0 = Delta4(Q)
    G = X.T @ X - np.eye(X.shape[0])
    dl, dl2 = np.linalg.norm(G), np.linalg.norm(G, 2)
    X1 = t2ns_step(X, h, MU)
    s1 = dF_I(polar(X1))
    return s0, D0, dl, dl2, s1


# ------------------------------------------------------------ random
print("=== random one-step checks (FP64) ===")
worst_abs, worst_rel, worst_ideal = -np.inf, -np.inf, -np.inf
n = 0
for t in range(6000):
    d = int(rng.choice([3, 4, 5, 6, 8, 12, 16]))
    Om = rand_skew(rng, d, ['haar', 'planes', 'coord'][t % 3])
    s = rng.uniform(0.01, C['s_in'])
    h = rng.uniform(0.0005, 0.0624)
    dl = rng.choice([0.0, 1e-8, 1e-5])
    X = make_state(Om, s, rng.standard_normal((d, d)), dl)
    s0, D0, dlx, dl2x, s1 = one_step(X, h)
    if D0 > 0.96 + 1e-9:
        continue                          # outside the gate-certified region (not admitted)
    B = step_bound(s0, D0, dlx, dl2x, h)
    worst_abs = max(worst_abs, s1 - B)
    worst_rel = max(worst_rel, (s1 - B) / max(s0 - B, 1e-12))   # violation relative to the certified decrease
    # ideal step with actual R and grad norm (orthogonal Q)
    Q = polar(X)
    A_hat = h * MU * skew(Q.T @ Q ** 3)
    R, _ = radial_R(Q)
    G2 = np.sum(gradE(Q, MU) ** 2)
    lhs = dF_I(Q @ expm(A_hat))
    rhs = np.sqrt(s0 ** 2 - 2 * h * MU * s0 * R + h * h * G2)
    worst_ideal = max(worst_ideal, lhs - rhs)
    n += 1
print(f"{n} admitted random states (d in 3..16, s in (0, 0.968], h in [0.0005, 0.0624], defect 0/1e-8/1e-5):")
print(f"   max [s_(k+1) - S_(k+1)] = {worst_abs:+.3e}   (<= 0: certificate holds)")
print(f"   max ideal-step violation d_F(Q exp(A_hat)) - sqrt(s^2 - 2 h mu s R + h^2|grad E|^2) = {worst_ideal:+.3e}")

# tightness on a coordinate plane near the bottom and the top
for (s, h) in [(0.05, 0.0624), (0.45, 0.045), (0.9, 0.0025), (0.968, 0.0025), (0.968, 0.007)]:
    Om = np.zeros((6, 6))
    Om[1, 0], Om[0, 1] = 1 / SQ2, -1 / SQ2
    s0, D0, dlx, dl2x, s1 = one_step(expm(s * Om), h)
    B = step_bound(s0, D0, dlx, dl2x, h)
    print(f"   coordinate plane s={s:.3f}, h={h:.4f}: actual s1 = {s1:.6f}, certified S1 = {B:.6f},"
          f" actual decrease {s0-s1:.6f} vs certified {s0-B:.6f}")

# ------------------------------------------------------------ adversarial
print("\n=== adversarial maximisation of s_(k+1) - S_(k+1) (Nelder-Mead, restarts) ===")
for d in [3, 4, 6]:
    m = d * (d - 1) // 2
    for (s, h) in [(0.2, 0.0624), (0.5, 0.045), (0.8, 0.015), (0.95, 0.007), (0.968, 0.0025)]:
        def viol(x):
            X = make_state(vec2skew(x, d), s)
            s0, D0, dlx, dl2x, s1 = one_step(X, h)
            if D0 > 0.96:
                return 1.0                     # not admitted by the entry gate: penalise
            return -(s1 - step_bound(s0, D0, dlx, dl2x, h))
        best = np.inf
        for r in range(5):
            x0 = rng.standard_normal(m)
            if r == 0:
                x0 = np.zeros(m)
                x0[0] = 1.0                   # start from a coordinate plane (admissible for s <= 0.968)
            res = minimize(viol, x0, method='Nelder-Mead',
                           options={'maxiter': 500, 'xatol': 1e-8, 'fatol': 1e-12})
            best = min(best, res.fun)
        print(f"   d={d} s={s:.3f} h={h:.4f}: max [s1 - S1] over admitted states = {-best:+.3e}")
