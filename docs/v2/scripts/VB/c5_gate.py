"""VB-5: Theorem B.3 triple oracle-free entry gate
   Gate(X) = det X > 0  and  delta_perp(X) <= delta_inv  and  Delta4(X) <= 0.960 - eps4(d, delta_inv)
eps4 reading (the one shown valid in c1): eps4 = sqrt(d)(M^3+M^2+M+1)(1 - sqrt(1-delta_inv)), M = max|X_ab| (also M=||X||_2).
 - the two spoofing examples
 - adversarial search for gate-passing X whose polar factor is far from B_d^+ (sufficiency)
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
from vb_lib import *

rng = np.random.default_rng(31415)
DINV = 1e-5
t0 = time.time()

def eps4(X, dinv=DINV, Mread='maxabs'):
    d = X.shape[0]
    M = np.max(np.abs(X)) if Mread == 'maxabs' else np.linalg.norm(X, 2)
    return np.sqrt(d) * (M ** 3 + M ** 2 + M + 1) * (1 - np.sqrt(1 - dinv))

def gate(X, dinv=DINV):
    g1 = np.linalg.det(X) > 0
    g2 = dperp(X) <= dinv
    g3 = delta4(X) <= 0.960 - eps4(X, dinv)
    return g1, g2, g3

print("=== spoofing examples ===")
d = 6
X1 = (8 / 7) ** 0.25 * coord_planes_rot(d, [np.pi / 4])[0]
Q1 = polar(X1)
print(f"scale spoof (8/7)^(1/4) diag(R45, I4): det={np.linalg.det(X1):.4f}, dperp={dperp(X1):.6f} (=sqrt6((8/7)^(1/2)-1)={np.sqrt(6)*(np.sqrt(8/7)-1):.6f}), "
      f"Delta4(X)={delta4(X1):.6f} (=2/7={2/7:.6f}), eps4={eps4(X1):.2e}; gates (det,dperp,Delta4) = {gate(X1)}; "
      f"polar factor: Delta4(Q)={delta4(Q1):.6f}, phi={np.degrees(dF(Q1, np.eye(d))/SQ2):.3f} deg (basin boundary/saddle)")
X2 = np.diag([-1.0] + [1.0] * (d - 1))
print(f"reflection spoof diag(-1,1,...,1): det={np.linalg.det(X2):.0f}, dperp={dperp(X2):.1e}, Delta4={delta4(X2):.1e}; gates = {gate(X2)}; "
      f"X in B_d^- (no real log, not in SO(d))")
print("necessity of each gate: without det -> X2 passes; without dperp -> X1 passes; without Delta4 -> any rotation (e.g. 45-deg plane) passes:",
      gate(coord_planes_rot(d, [np.pi / 4])[0]))

print("=== sufficiency: maximise d_F(polar X, nearest B^+) over gate-passing X ===")
def unpack(x, d):
    iu = np.triu_indices(d, 1)
    A = np.zeros((d, d)); A[iu] = x; return A - A.T
def unpack_sym(x, d):
    iu = np.triu_indices(d, 0)
    S = np.zeros((d, d)); S[iu] = x; return S + S.T - np.diag(np.diag(S))
def build(x, d, kscale):
    na = d * (d - 1) // 2
    A = unpack(x[:na], d)
    S = unpack_sym(x[na:], d)
    nS = np.linalg.norm(S)
    if nS > 0:
        S = S / nS * kscale
    return expm(A) @ (np.eye(d) + S)
def obj(x, d, kscale):
    X = build(x, d, kscale)
    g1, g2, g3 = gate(X)
    if not g1:
        return 10.0
    Q = polar(X)
    P = nearest_Bplus_chordal(Q)
    dist = dF(Q, P)
    viol = max(0.0, delta4(X) - (0.960 - eps4(X))) + max(0.0, dperp(X) - DINV)
    return -dist + 1e3 * viol
overall = 0.0
for d in (3, 4, 6, 8, 16):
    best = 0.0; bestX = None
    nr = 5 if d <= 6 else (3 if d == 8 else 1)
    for r in range(nr):
        na = d * (d - 1) // 2; ns = d * (d + 1) // 2
        x0 = np.concatenate([rng.standard_normal(na) * rng.choice([0.2, 0.5]), rng.standard_normal(ns)])
        if r == 0:   # seed near the extremal coordinate plane at the boundary
            A0 = np.zeros((d, d)); A0[1, 0] = 0.68; A0[0, 1] = -0.68
            x0[:na] = (A0 - A0.T)[np.triu_indices(d, 1)] / 2 + 0.01 * rng.standard_normal(na)
        res = minimize(obj, x0, args=(d, 0.45 * DINV), method='Powell', options={'maxfev': (40000 if d <= 6 else (60000 if d == 8 else 40000)), 'xtol': 1e-10, 'ftol': 1e-14})
        X = build(res.x, d, 0.45 * DINV)
        if all(gate(X)):
            Q = polar(X); P = nearest_Bplus_chordal(Q); dist = dF(Q, P)
            if dist > best:
                best, bestX = dist, X
    overall = max(overall, best)
    Q = polar(bestX)
    print(f"d={d:2d}: max d_F(polar X, B^+) over gate-passing X found = {best:.9f} (bound 0.968339183); "
          f"Delta4(X)={delta4(bestX):.6f}, dperp={dperp(bestX):.1e}, angles(deg) {np.round(np.degrees(np.sort(angles(nearest_Bplus_chordal(Q).T @ Q))[::-1][:4]), 3)}"
          f"   [{time.time()-t0:.0f}s]")
print(f"overall max d_F among gate-passing X: {overall:.9f} <= 0.968339183: {overall <= 0.968339183 + 1e-9}")

print("=== targeted spoof families (all must be rejected or lie inside the basin) ===")
fam = 0; bad = 0
for d in (4, 6, 8, 16):
    for _ in range(2000):
        kind = rng.integers(0, 5)
        if kind == 0:     # near 45-deg midpoint, single plane + small oblique
            Q, A = coord_planes_rot(d, [np.pi / 4 + rng.uniform(-0.1, 0.1)])
            Q = Q @ expm(rand_skew(d, rng, 0.05))
        elif kind == 1:   # multi-plane near midpoints
            Q, A = coord_planes_rot(d, list(rng.uniform(0.3, 0.8, size=rng.integers(2, d // 2 + 1))))
        elif kind == 2:   # near B^- elements (reflection times rotation)
            Q = np.diag([-1.0] + [1.0] * (d - 1)) @ expm(rand_skew(d, rng, 0.3))
        elif kind == 3:   # scaled saddles with sub-threshold defect
            Q, A = coord_planes_rot(d, [np.pi / 4])
            Q = Q * (1 + rng.uniform(-1, 1) * DINV / (2 * np.sqrt(d)))
        else:             # random rotations
            Q = rand_SO(d, rng)
        S = sym(rng.standard_normal((d, d))); S *= rng.uniform(0, 0.5) * DINV / np.linalg.norm(S)
        X = Q @ (np.eye(d) + S)
        fam += 1
        if all(gate(X)):
            Qp = polar(X); P = nearest_Bplus_chordal(Qp)
            if np.linalg.det(Qp) < 0 or dF(Qp, P) > 0.968339183 + 1e-12:
                bad += 1
print(f"{fam} targeted candidates; gate-passing with polar factor outside d_F<=0.968339 of B^+: {bad}")
print(f"[{time.time()-t0:.0f}s]")
