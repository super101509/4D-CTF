"""VB-4: Lemma B.2 / converse: Delta4 sandwich, global entry, forward/reverse bounds.
Readings: d_F(Q,P) = ||log(P^T Q)||_F, phi = d_F/sqrt2, P0 = chordal-nearest signed permutation (Hungarian);
theta_j = principal angles of P^T Q.
 (a) Delta4(Q) < 1  =>  P0 in B_d^+ and phi(Q,P0) < pi/4
 (b) inf_{phi >= pi/4} Delta4  (claimed 1.000071)
 (c) Delta4(Q) >= sin^2(2 phi) for phi <= pi/4 (any P in B_d^+); multi-plane version Delta4 >= sum_j sin^2(2 theta_j)
 (d) numeric consequences 0.960 -> 0.968339, 0.413 -> 0.493649 / 20 deg
 (e) Delta4(Q) <= 4(d - tr P^T Q) = 2||Q-P||_F^2 <= 2 d_F^2, sup ratio
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm, expm_frechet
from scipy.optimize import minimize
from vb_lib import *

rng = np.random.default_rng(7)
t0 = time.time()

def unpack(x, d):
    iu = np.triu_indices(d, 1)
    A = np.zeros((d, d)); A[iu] = x; return A - A.T

def pack(G, d):
    iu = np.triu_indices(d, 1)
    return (G - G.T)[iu]   # gradient wrt upper entries of A = X - X^T

def d4_and_grad(A):
    Q = expm(A)
    C = Q ** 3
    # d Delta4 = -4 <Q^{o3}, L_exp(A, dA)> = -4 <L_exp(A^T, Q^{o3}), dA>
    _, G = expm_frechet(A.T, C)
    return delta4(Q), -4.0 * G, Q

print("=== (c) forward bound: min Delta4(exp A) on the sphere ||A||_F = sqrt2*phi vs sin^2(2 phi) ===")
def min_on_sphere(d, phi, restarts, extra_penalty=None):
    r = SQ2 * phi
    best = (np.inf, None)
    def f(x):
        n = np.linalg.norm(x)
        y = x / n
        A = unpack(y, d) * (r / SQ2)  # ||A||_F = sqrt2 * ||y|| * r/sqrt2 = r
        val, G, Q = d4_and_grad(A)
        g = pack(G, d) * (r / SQ2)
        g = (g - y * np.dot(y, g)) / n
        if extra_penalty is not None:
            pv, pg = extra_penalty(Q, A)
            val += pv
        return val, g
    for k in range(restarts):
        x0 = rng.standard_normal(d * (d - 1) // 2)
        if k % 3 == 0:  # start near a random oblique single plane
            u = rng.standard_normal(d); v = rng.standard_normal(d)
            u /= np.linalg.norm(u); v -= u * (u @ v); v /= np.linalg.norm(v)
            x0 = pack(np.outer(v, u) - np.outer(u, v), d) * 0.5 + 0.05 * x0
        res = minimize(f, x0, jac=True, method='L-BFGS-B', options={'maxiter': 3000, 'gtol': 1e-12, 'ftol': 1e-15})
        if res.fun < best[0]:
            A = unpack(res.x / np.linalg.norm(res.x), d) * (r / SQ2)
            best = (res.fun, A)
    return best

rows = []
for d in (3, 4, 5, 6, 8, 12, 16):
    for phi in (0.1, 0.3, 0.45, 0.6, 0.684719, 0.75, np.pi / 4):
        restarts = 9 if d <= 8 else 5
        val, A = min_on_sphere(d, phi, restarts)
        Q = expm(A)
        th = np.sort(angles(Q))[::-1]
        lb = np.sin(2 * phi) ** 2
        rows.append((d, phi, val, lb, val - lb))
        print(f"d={d:2d} phi={phi:.6f} ({np.degrees(phi):6.3f} deg): min Delta4 = {val:.12f}, sin^2(2phi) = {lb:.12f}, "
              f"margin = {val - lb:+.2e}; minimiser angles(deg) {np.round(np.degrees(th[:4]), 4)}; "
              f"entries>|0.01| per row max {np.max(np.sum(np.abs(Q - np.eye(d)) > 1e-3, axis=1))}")
print(f"overall min margin (c): {min(r[4] for r in rows):+.3e}   [{time.time()-t0:.0f}s]")

print("=== (a)/(b): minimise Delta4 subject to phi(Q, chordal-nearest B^+) >= pi/4 ===")
# Penalised search over all of SO(d): objective Delta4(Q) + K*max(0, pi/4 - phi_c(Q))^2 (derivative-free)
def phi_c(Q):
    P = nearest_Bplus_chordal(Q)
    return dF(Q, P) / SQ2, P
def obj_ab(x, d, K=50.0):
    A = unpack(x, d)
    Q = expm(A)
    ph, P = phi_c(Q)
    return delta4(Q) + K * max(0.0, np.pi / 4 - ph) ** 2
best_ab = {}
for d in (3, 4, 5, 6, 8):
    best = np.inf; bq = None
    for k in range(12):
        x0 = rng.standard_normal(d * (d - 1) // 2) * rng.choice([0.3, 0.6, 1.0, 2.0])
        res = minimize(obj_ab, x0, args=(d,), method='Powell', options={'maxiter': 20000, 'xtol': 1e-9, 'ftol': 1e-13})
        Q = expm(unpack(res.x, d)); ph, P = phi_c(Q)
        if ph >= np.pi / 4 - 1e-6 and delta4(Q) < best:
            best, bq = delta4(Q), (ph, P, Q)
    ph, P, Q = bq
    best_ab[d] = best
    print(f"d={d}: min Delta4 found with phi_c >= pi/4: {best:.9f} (phi_c = {np.degrees(ph):.4f} deg; angles of P0^T Q (deg) "
          f"{np.round(np.degrees(np.sort(angles(P.T @ Q))[::-1][:4]), 3)})")
print(f"exact value at 45-deg coordinate plane: Delta4 = {delta4(coord_planes_rot(4, [np.pi/4])[0]):.15f}   [{time.time()-t0:.0f}s]")

print("=== (a) random/structured sampling: Delta4<1 => P0 in B^+ and phi<pi/4; forward/reverse bounds ===")
viol = dict(a_det=0, a_phi=0, c=0, cmulti=0, e1=0, e2=0)
cnt = 0; cnt_lt1 = 0
min_gap_c = np.inf; max_ratio_e = 0; max_ratio_e2 = 0; max_ratio_chord = 0
for d in range(3, 17):
    for _ in range(1500 if d <= 8 else 600):
        kind = rng.integers(0, 4)
        if kind == 0:
            A = rand_skew(d, rng, rng.uniform(0.02, 1.2) / np.sqrt(d))
        elif kind == 1:  # few oblique planes
            k = rng.integers(1, d // 2 + 1)
            V = rand_SO(d, rng)
            A = np.zeros((d, d))
            for j in range(k):
                t = rng.uniform(0, 1.2)
                A += t * (np.outer(V[:, 2*j+1], V[:, 2*j]) - np.outer(V[:, 2*j], V[:, 2*j+1]))
        elif kind == 2:  # coordinate planes
            k = rng.integers(1, d // 2 + 1)
            _, A = coord_planes_rot(d, rng.uniform(0, 1.0, size=k))
        else:
            A = rand_skew(d, rng, rng.uniform(0.5, 3.0) / np.sqrt(d))
        P_r = np.eye(d)[rng.permutation(d)] * rng.choice([-1, 1], size=d)
        if np.linalg.det(P_r) < 0:
            P_r[0] *= -1
        Q = P_r @ expm(A)
        D4 = delta4(Q)
        P0, c, pos = nearest_signed_perm(Q)
        cnt += 1
        if D4 < 1:
            cnt_lt1 += 1
            if not pos:
                viol['a_det'] += 1
            ph = dF(Q, P0) / SQ2
            if not ph < np.pi / 4:
                viol['a_phi'] += 1
            gap = D4 - np.sin(2 * ph) ** 2
            min_gap_c = min(min_gap_c, gap)
            if gap < -1e-12:
                viol['c'] += 1
            th = angles(P0.T @ Q)
            if np.max(th) <= np.arccos(1 / np.sqrt(6)):
                sm = 0.5 * np.sum(np.sin(2 * th) ** 2)  # each plane appears twice in eigenvalues
                if D4 < sm - 1e-12:
                    viol['cmulti'] += 1
        # reverse bound with chordal nearest in B^+ (any P works)
        Pp = nearest_Bplus_chordal(Q)
        ch2 = np.linalg.norm(Q - Pp) ** 2
        df = dF(Q, Pp)
        if ch2 > 1e-14:
            max_ratio_chord = max(max_ratio_chord, D4 / (2 * ch2))
            max_ratio_e2 = max(max_ratio_e2, D4 / df ** 2)
        if D4 > 4 * (d - np.trace(Pp.T @ Q)) + 1e-12:
            viol['e1'] += 1
        if 2 * ch2 > 2 * df ** 2 + 1e-12:
            viol['e2'] += 1
print(f"samples {cnt} (Delta4<1: {cnt_lt1}); violations: {viol}")
print(f"min [Delta4 - sin^2(2phi)] over Delta4<1 samples: {min_gap_c:+.3e}; max Delta4/(2||Q-P||^2) = {max_ratio_chord:.9f}; "
      f"max Delta4/d_F^2 = {max_ratio_e2:.9f}   [{time.time()-t0:.0f}s]")

print("=== (e) adversarial sup of Delta4/(2||Q-P||_F^2) and Delta4/d_F^2 (P = I, Q = exp A) ===")
for d in (3, 6, 8):
    for r in (1e-3, 1e-2, 0.1, 0.5):
        best1 = 0; best2 = 0
        for k in range(6):
            def f(x):
                y = x / np.linalg.norm(x); A = unpack(y, d) * (r / SQ2)
                Q = expm(A)
                return -delta4(Q) / (2 * np.linalg.norm(Q - np.eye(d)) ** 2)
            res = minimize(f, rng.standard_normal(d * (d - 1) // 2), method='Powell', options={'maxiter': 6000})
            best1 = max(best1, -res.fun)
            y = res.x / np.linalg.norm(res.x); A = unpack(y, d) * (r / SQ2)
            best2 = max(best2, delta4(expm(A)) / r ** 2)
        print(f"d={d} ||A||_F={r:g}: max Delta4/(2||Q-I||^2) = {best1:.9f}, Delta4/d_F^2 at that point = {best2:.9f}")
for t in (1e-3, 3.57e-3, 1e-2, 0.1):
    Q, A = coord_planes_rot(4, [t])
    print(f"coordinate plane theta={t:g}: Delta4/d_F^2 = {delta4(Q)/(2*t*t):.9f}")

print("=== (d) numeric consequences ===")
phi96 = 0.5 * np.arcsin(np.sqrt(0.960)); phi413 = 0.5 * np.arcsin(np.sqrt(0.413))
phi_crit = 0.6984655  # placeholder, recomputed below from cos^3 = phi sin
from scipy.optimize import brentq
phi_crit = brentq(lambda p: np.cos(p) ** 3 - p * np.sin(p), 0.5, 0.8)
print(f"Delta4<=0.960: phi <= {phi96:.9f} rad = {np.degrees(phi96):.6f} deg, d_F <= {SQ2*phi96:.9f}; s_crit = sqrt2*phi_crit = {SQ2*phi_crit:.9f} "
      f"(phi_crit = {np.degrees(phi_crit):.6f} deg); margin s_crit - d_F = {SQ2*phi_crit - SQ2*phi96:.6f}")
print(f"Delta4<=0.413: phi <= {phi413:.9f} rad = {np.degrees(phi413):.6f} deg, d_F <= {SQ2*phi413:.9f} vs stated 0.493649 = sqrt2*20deg = {SQ2*np.radians(20):.9f}; theta_max <= phi")
print(f"s_opt = 0.533852 -> 0.413 exit implies d_F <= {SQ2*phi413:.6f} < s_opt: {SQ2*phi413 < 0.533852}")
print(f"Delta4 = 1 boundary: d_F = sqrt2*pi/4 = {SQ2*np.pi/4:.6f} = pi/(2 sqrt2)")
print(f"[{time.time()-t0:.0f}s]")
