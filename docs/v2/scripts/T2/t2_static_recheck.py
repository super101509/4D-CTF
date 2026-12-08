"""Chapter 2: re-check of the chapter-1 static inputs used here, and crystal-separation constants.

 S1  R(s, Om) >= g(s/sqrt2)        (lock inequality)                random + adversarial, d = 3..8
 S2  Delta4(Q) >= sin^2(sqrt2 s)    (forward bound, s <= pi/(2 sqrt2))
 S3  Delta4(Q) <= 2 s^2             (reverse bound, any crystal point)
 S4  entry lemma: Delta4 < 1  =>  argmax signed permutation P0 in B_d^+, d_F(Q,P0) < pi/(2 sqrt2), P0 nearest
 S5  min distance between distinct crystal points: B_d^+ -> pi/sqrt2 ; rho(S_k) -> 2 sqrt2 pi/3
 S6  conjecture probe: min over directions of R(s, Om) vs the coordinate-plane value Rcp(s)
 S7  wrong-crystal acceptance radius with the 3A subgroup check (rho(S_5) in B_6^+)
"""
import os
import sys
import itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize, linear_sum_assignment
from t2lib import SQ2, g, gs, Rcp, Delta4, dF_I, rand_skew, vec2skew, constants

rng = np.random.default_rng(5)
C = constants()


def R_of(Om, s):
    U = expm(s * Om)
    return -np.sum(U ** 3 * (U @ Om))


def best_min(fun, m, restarts=6, maxiter=600, x0s=()):
    best = np.inf
    starts = list(x0s) + [rng.standard_normal(m) for _ in range(restarts)]
    for x0 in starts:
        res = minimize(fun, x0, method='Nelder-Mead', options={'maxiter': maxiter, 'xatol': 1e-9, 'fatol': 1e-13})
        best = min(best, res.fun)
    return best


# ---------------------------------------------------------------- S1, S2, S3 random
print("=== S1-S3 random (20000 samples, d = 3..12) ===")
w1, w2, w3 = np.inf, np.inf, -np.inf
for t in range(20000):
    d = int(rng.integers(3, 13))
    Om = rand_skew(rng, d, ['haar', 'planes', 'coord'][t % 3])
    s = rng.uniform(1e-3, C['r_vor'] - 1e-3)
    U = expm(s * Om)
    w1 = min(w1, R_of(Om, s) - gs(s))
    w2 = min(w2, Delta4(U) - np.sin(SQ2 * s) ** 2)
    w3 = max(w3, Delta4(U) / (2 * s * s))
print(f"min [R - g] = {w1:+.3e};  min [Delta4 - sin^2(sqrt2 s)] = {w2:+.3e};  max Delta4/(2 s^2) = {w3:.6f}")

print("\n=== S1/S2/S6 adversarial over directions at fixed s (Nelder-Mead) ===")
print("  s     d   min_dir R      g(s/sqrt2)   Rcp(s)     min R - g     min R - Rcp   min D4 - sin^2")
for s in [0.2, 0.5, 0.7, 0.85, 0.95, 0.968339, 0.98]:
    for d in [3, 4, 6]:
        m = d * (d - 1) // 2
        x0 = np.zeros(m)
        x0[0] = 1.0
        x1 = rng.standard_normal(m)
        mR = best_min(lambda x: R_of(vec2skew(x, d), s), m, restarts=4, x0s=[x0 + 0.1 * x1])
        mD = best_min(lambda x: Delta4(expm(s * vec2skew(x, d))) - np.sin(SQ2 * s) ** 2, m, restarts=3,
                      x0s=[x0 + 0.1 * x1])
        print(f"  {s:.4f} {d}   {mR:.6f}     {gs(s):.6f}     {Rcp(s):.6f}   {mR-gs(s):+.3e}    {mR-Rcp(s):+.3e}"
              f"    {mD:+.3e}")

# ---------------------------------------------------------------- S3 adversarial
print("\n=== S3 reverse bound adversarial: max Delta4/(2 d_F^2) ===")
for d in [3, 4, 6]:
    m = d * (d - 1) // 2
    f = lambda x: -Delta4(expm((0.02 + 2.0 / (1 + np.exp(-np.clip(x[-1], -40, 40)))) * vec2skew(x[:-1], d))) / (
        2 * (0.02 + 2.0 / (1 + np.exp(-np.clip(x[-1], -40, 40)))) ** 2)
    print(f"  d={d}: {-best_min(f, m + 1, restarts=6):.8f}  (<= 1)")

# ---------------------------------------------------------------- S4 entry lemma
print("\n=== S4 entry lemma (random states with Delta4 < 1) ===")


def argmax_signed_perm(Q):
    d = Q.shape[0]
    P = np.zeros((d, d))
    rows = np.argmax(np.abs(Q), axis=0)
    if len(set(rows)) < d:
        return None
    for b, a in enumerate(rows):
        P[a, b] = np.sign(Q[a, b])
    return P


n_ok, n_tot, worst_phi, worst_hung = 0, 0, 0.0, 0
for t in range(20000):
    d = int(rng.integers(3, 11))
    perm = rng.permutation(d)
    P = np.eye(d)[:, perm] * rng.choice([-1, 1], d)
    if np.linalg.det(P) < 0:
        P[:, 0] *= -1
    U = P @ expm(rng.uniform(0.3, 1.5) * rand_skew(rng, d, ['haar', 'planes', 'coord'][t % 3]))
    if Delta4(U) >= 1:
        continue
    n_tot += 1
    P0 = argmax_signed_perm(U)
    ok = P0 is not None and np.linalg.det(P0) > 0
    if ok:
        phi = dF_I(P0.T @ U) / SQ2
        worst_phi = max(worst_phi, phi)
        ok = phi < np.pi / 4
        # Hungarian decoding (max sum |U_ab| over assignments, signs from U) agrees with P0
        r, c = linear_sum_assignment(-np.abs(U))
        H = np.zeros((d, d))
        H[r, c] = np.sign(U[r, c])
        if not np.allclose(H, P0):
            worst_hung += 1
    n_ok += ok
print(f"{n_tot} states with Delta4 < 1: entry lemma holds in {n_ok}; max phi = {np.degrees(worst_phi):.4f} deg (< 45);"
      f" Hungarian != argmax in {worst_hung} cases")
U = expm((np.pi / 4) * np.array([[0, -1, 0], [1, 0, 0], [0, 0, 0]]))
print(f"tightness: 45-deg coordinate-plane rotation has Delta4 = {Delta4(U):.12f}")

# ---------------------------------------------------------------- S5 separation
print("\n=== S5 minimal distance between distinct crystal points ===")
for d in [3, 4, 5]:
    best = np.inf
    for perm in itertools.permutations(range(d)):
        for signs in itertools.product([-1, 1], repeat=d):
            P = np.eye(d)[:, list(perm)] * np.array(signs)
            if np.linalg.det(P) < 0 or np.allclose(P, np.eye(d)):
                continue
            w = np.angle(np.linalg.eigvals(P))
            if np.any(np.abs(np.abs(w) - np.pi) < 1e-9):
                dd = np.sqrt(np.sum(np.minimum(np.abs(w), np.pi) ** 2))
            else:
                dd = np.sqrt(np.sum(w ** 2))
            best = min(best, dd)
    print(f"  B_{d}^+: min d_F(I, P) = {best:.6f}   (pi/sqrt2 = {np.pi/SQ2:.6f})")


def rho(perm, k):
    d = k + 1
    M = np.zeros((d, d))
    for i, j in enumerate(perm):
        M[j, i] = 1
    inv = sum(1 for i in range(k) for j in range(i + 1, k) if perm[i] > perm[j])
    M[k, k] = (-1) ** inv
    return M


for k in [5, 7]:
    best = np.inf
    arg = None
    for perm in itertools.permutations(range(k)):
        if perm == tuple(range(k)):
            continue
        w = np.angle(np.linalg.eigvals(rho(perm, k)))
        dd = np.sqrt(np.sum(np.abs(w) ** 2))
        if dd < best:
            best, arg = dd, perm
    print(f"  rho(S_{k}) in B_{k+1}^+: min d_F(I, rho(g)) = {best:.6f} at {arg}  (2 sqrt2 pi/3 = {2*SQ2*np.pi/3:.6f})")

# ---------------------------------------------------------------- S7 wrong-crystal acceptance with 3A
print("\n=== S7 closest accepted state that decodes to a WRONG crystal point P' (distance from the intended I) ===")


def closest_wrong(Pp, d, thr=0.96):
    m = d * (d - 1) // 2

    def f(x):
        A = vec2skew(x[:m], d) * (C['s_in'] / (1 + np.exp(-np.clip(x[m], -40, 40))))
        Q = Pp @ expm(A)
        pen = max(0.0, Delta4(expm(A)) - thr)
        return dF_I(Q) + 1e3 * pen
    best = np.inf
    for r in range(10):
        x0 = np.concatenate([rng.standard_normal(m), [3.0]])
        res = minimize(f, x0, method='Nelder-Mead', options={'maxiter': 3000, 'xatol': 1e-9, 'fatol': 1e-12})
        best = min(best, res.fun)
    return best


d = 6
J = np.zeros((d, d)); J[1, 0], J[0, 1] = 1, -1
P_sq = expm((np.pi / 2) * J)                      # signed transposition in B_6^+ \ rho(S_5)
P_3c = rho((1, 2, 0, 3, 4), 5)                     # 3-cycle in rho(S_5)
print(f"  B_6^+ neighbour (quarter turn), d_F(I,P') = {dF_I(P_sq):.6f}: closest accepted wrong state at"
      f" d_F = {closest_wrong(P_sq, d):.6f}  (bound pi/sqrt2 - s_in = {np.pi/SQ2 - C['s_in']:.6f})")
print(f"  rho(S_5) 3-cycle, d_F(I,P') = {dF_I(P_3c):.6f}: closest accepted wrong state at"
      f" d_F = {closest_wrong(P_3c, d):.6f}  (bound 2 sqrt2 pi/3 - s_in = {2*SQ2*np.pi/3 - C['s_in']:.6f})")
