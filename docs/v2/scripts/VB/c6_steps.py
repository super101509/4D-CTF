"""VB-6: step counts of X_{k+1} = R_NS(X_k T2(A_k)), A_k = h mu skew(X_k^T X_k^{o3}), mu=8, m=1.
Inferred shell rule (stated in report): fixed step-count schedule h=0.0025 for steps 1..241, 0.020 for 242..299,
0.045 for 300..309 (241+58+10), with exit at the first k where Delta4(X_k) <= 0.413 (observable, checked every step).
Also run: Delta4-triggered variant and h1-only.
Adversarial search over starting directions on the entry boundary Delta4(Q0) = 0.960 (worst admissible polar factor),
d = 6, 8, 16; plus FP32 run for d = 8.
Usage: python3 c6_steps.py [quick]
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize, brentq
from vb_lib import *

QUICK = len(sys.argv) > 1 and sys.argv[1] == 'quick'
SKIP12 = len(sys.argv) > 1 and sys.argv[1] == 'skip12'
rng = np.random.default_rng(99)
MU = 8.0
H = (0.0025, 0.020, 0.045)
NSH = (241, 58, 10)
EXIT = 0.413
ENTRY = 0.960
t0 = time.time()

def schedule_S(k, hs=H, ns=NSH):
    """h for step index k = 0,1,... under the fixed 3-shell schedule; None when exhausted."""
    if k < ns[0]:
        return hs[0]
    if k < ns[0] + ns[1]:
        return hs[1]
    if k < ns[0] + ns[1] + ns[2]:
        return hs[2]
    return None

def run(X0, sched=schedule_S, dtype=np.float64, maxk=2000, record=False):
    X = X0.astype(dtype)
    D = [delta4(X.astype(np.float64))]
    k = 0
    while D[-1] > EXIT:
        h = sched(k)
        if h is None or k >= maxk:
            return np.inf, X, D
        X = regen_step(X, h, MU, 1, dtype)
        k += 1
        D.append(delta4(X.astype(np.float64)))
    # fractional count (continuous surrogate for optimisation)
    frac = (k - 1) + (D[-2] - EXIT) / (D[-2] - D[-1]) if k >= 1 else 0.0
    return (k, frac), X, D

def boundary_start(B, target=ENTRY):
    """Q0 = exp(c B) with c the first crossing of Delta4 = target along the ray (B unit Frobenius skew)."""
    cs = np.linspace(0, 3.0, 301)
    prev = 0.0
    for c in cs[1:]:
        v = delta4(expm(c * B)) - target
        if v >= 0:
            cc = brentq(lambda t: delta4(expm(t * B)) - target, prev, c, xtol=1e-15)
            return expm(cc * B), cc
        prev = c
    return None, None

def unit_skew_from(x, d):
    iu = np.triu_indices(d, 1)
    A = np.zeros((d, d)); A[iu] = x; A = A - A.T
    return A / np.linalg.norm(A)

# ---------------------------------------------------------------------------------------------
print("=== 0. continuous-time references ===")
g = lambda p: np.cos(p) ** 3 * np.sin(p) - p * np.sin(p) ** 2
from scipy.integrate import quad
phi_in = 0.5 * np.arcsin(np.sqrt(ENTRY))
phi_ex = np.sqrt((EXIT - 8.0e-5) / 2) / SQ2
Tw = quad(lambda p: 1 / (MU * g(p)), phi_ex, phi_in, limit=200)[0]
Tc = (np.log(ENTRY / (1 - ENTRY)) - np.log(EXIT / (1 - EXIT))) / (2 * MU)
print(f"coordinate plane (dDelta4/dt = -2 mu Delta4(1-Delta4)): T = {Tc:.6f} -> {Tc/H[0]:.2f} steps of h1")
print(f"worst-case radial bound of Sec.4.1 (dphi/dt <= -mu g(phi)), d_F 0.968339 -> 0.454379: T = {Tw:.6f} -> {Tw/H[0]:.1f} steps of h1")

# ---------------------------------------------------------------------------------------------
if not SKIP12:
  print("=== 1. check of the Sec.4.1 radial force inequality F_rad >= mu sqrt2 (cos^3 phi sin phi - phi sin^2 phi) ===")
  def frad_ratio_gap(x, d, phi):
      B = unit_skew_from(x, d)
      A = SQ2 * phi * B
      U = expm(A)
      M = U.T @ (U ** 3)
      F = -MU * np.sum(M * B)           # F_rad = -mu <U^T U^{o3}, A/||A||_F>
      return F / MU - SQ2 * g(phi)
  worst_gap = np.inf
  for d in ((3, 4, 6) if QUICK else (3, 4, 5, 6, 8)):
      for phi in (0.1, 0.3, 0.5, 0.6, 0.65, 0.684719, 0.69):
          best = np.inf
          for r in range(3 if QUICK else 6):
              res = minimize(frad_ratio_gap, rng.standard_normal(d * (d - 1) // 2), args=(d, phi), method='Powell',
                             options={'maxiter': 8000, 'xtol': 1e-9, 'ftol': 1e-13})
              best = min(best, res.fun)
          coord = np.sin(4 * phi) / (2 * SQ2) - SQ2 * g(phi)
          worst_gap = min(worst_gap, best)
          print(f"  d={d} phi={phi:.6f}: min_dir [F_rad/mu - sqrt2 g] = {best:+.6e} (coordinate-plane value {coord:+.6e})")
  print(f"  overall min gap: {worst_gap:+.3e}   [{time.time()-t0:.0f}s]")

  # ---------------------------------------------------------------------------------------------
  print("=== 2. Lojasiewicz ratio rho(U) = 2||skew(U^T U^{o3})||_F^2 / (Delta4(1-Delta4)) on Delta4 in [0.413, 0.96] ===")
  print("    (rho = 1 on every coordinate-plane rotation; rho >= 1 everywhere would make the coordinate plane the slowest flow)")
  def rho_at(x, d, D):
      B = unit_skew_from(x, d)
      Q, c = boundary_start(B, D)
      if Q is None:
          return 10.0
      S = skew(Q.T @ (Q ** 3))
      return 2 * np.sum(S * S) / (D * (1 - D))
  rmin_all = np.inf
  for d in ((3, 4, 6) if QUICK else (3, 4, 6, 8)):
      for D in (0.413, 0.6, 0.8, 0.9, 0.96):
          best = np.inf
          for r in range(2 if QUICK else 4):
              res = minimize(rho_at, rng.standard_normal(d * (d - 1) // 2), args=(d, D), method='Nelder-Mead',
                             options={'maxiter': 1500 if QUICK else 4000, 'xatol': 1e-8, 'fatol': 1e-12})
              best = min(best, res.fun)
          rmin_all = min(rmin_all, best)
          print(f"  d={d} Delta4={D}: min rho = {best:.9f}")
  print(f"  overall min rho found: {rmin_all:.9f}   [{time.time()-t0:.0f}s]")

# ---------------------------------------------------------------------------------------------
print("=== 3. structured starts on the boundary Delta4(Q0) = 0.960 (FP64, schedule 241/58/10) ===")
def report(name, Q0, d, perturb=0.0):
    X0 = Q0
    if perturb > 0:
        K = sym(rng.standard_normal((d, d))); K *= perturb / np.linalg.norm(K)
        X0 = Q0 @ (np.eye(d) + K)
    (k, fr), X, D = run(X0)
    print(f"  {name:38s} d={d:2d}: steps {k:3d} (frac {fr:7.3f}); Delta4(X0)={delta4(X0):.6f}, dperp(X0)={dperp(X0):.1e}, "
          f"dperp(X1)<= {dperp(regen_step(X0, H[0])):.2e}, final dperp {dperp(X):.1e}, final Delta4 {D[-1]:.4f}")
    return k, fr
results = []
for d in (6, 8, 16):
    th1 = 0.5 * np.arcsin(np.sqrt(ENTRY))
    Q0, _ = coord_planes_rot(d, [th1]); results.append(report(f"1-plane coord {np.degrees(th1):.3f} deg", Q0, d))
    Q0, _ = coord_planes_rot(d, [np.radians(39.15)]); results.append(report("1-plane coord 39.15 deg", Q0, d))
    Q0, _ = coord_planes_rot(d, [np.radians(39.15)]); results.append(report("1-plane coord 39.15 deg + 8e-6 off-manifold", Q0, d, perturb=8e-6 / 2))
    th3 = 0.5 * np.arcsin(np.sqrt(ENTRY / 3))
    Q0, _ = coord_planes_rot(d, [th3] * 3); results.append(report(f"3-plane equiangular coord {np.degrees(th3):.3f} deg", Q0, d))
    if d >= 8:
        th4 = 0.5 * np.arcsin(np.sqrt(ENTRY / 4))
        Q0, _ = coord_planes_rot(d, [th4] * 4); results.append(report(f"4-plane equiangular coord {np.degrees(th4):.3f} deg", Q0, d))
    # oblique single plane
    u = rng.standard_normal(d); v = rng.standard_normal(d); u /= np.linalg.norm(u); v -= (u @ v) * u; v /= np.linalg.norm(v)
    B = (np.outer(v, u) - np.outer(u, v)); B /= np.linalg.norm(B)
    Q0, c = boundary_start(B); results.append(report("1-plane oblique random", Q0, d))
    # 45/45 mixture of a coordinate plane and a nearby oblique direction
    Bc = np.zeros((d, d)); Bc[1, 0] = 1; Bc[0, 1] = -1; Bc /= np.linalg.norm(Bc)
    B2 = Bc + 0.3 * unit_skew_from(rng.standard_normal(d * (d - 1) // 2), d); B2 /= np.linalg.norm(B2)
    Q0, c = boundary_start(B2); results.append(report("coord plane + 0.3 random", Q0, d))
print(f"  [{time.time()-t0:.0f}s]")

# ---------------------------------------------------------------------------------------------
print("=== 4. random boundary starts ===")
for d in (6, 8, 16):
    worst = (0, 0, None)
    n = 60 if QUICK else (400 if d < 16 else 200)
    for i in range(n):
        B = unit_skew_from(rng.standard_normal(d * (d - 1) // 2) * (rng.random() < 0.5 and 1.0 or 0.0) + 0.0, d) if False else None
        kind = i % 3
        if kind == 0:
            B = unit_skew_from(rng.standard_normal(d * (d - 1) // 2), d)
        elif kind == 1:
            k = rng.integers(1, d // 2 + 1); V = rand_SO(d, rng); A = np.zeros((d, d))
            for j in range(k):
                t = rng.uniform(0.1, 1)
                A += t * (np.outer(V[:, 2*j+1], V[:, 2*j]) - np.outer(V[:, 2*j], V[:, 2*j+1]))
            B = A / np.linalg.norm(A)
        else:
            Bc = np.zeros((d, d)); p, q = rng.choice(d, 2, replace=False); Bc[q, p] = 1; Bc[p, q] = -1
            B = Bc / SQ2 + rng.uniform(0, 0.5) * unit_skew_from(rng.standard_normal(d * (d - 1) // 2), d)
            B /= np.linalg.norm(B)
        Q0, c = boundary_start(B)
        if Q0 is None:
            continue
        (k, fr), X, D = run(Q0)
        if fr > worst[1]:
            worst = (k, fr, B)
    print(f"  d={d:2d}: {n} random boundary starts: worst steps {worst[0]} (frac {worst[1]:.3f})   [{time.time()-t0:.0f}s]")

# ---------------------------------------------------------------------------------------------
print("=== 5. adversarial maximisation of the (fractional) step count over boundary directions ===")
def neg_steps(x, d):
    B = unit_skew_from(x, d)
    Q0, c = boundary_start(B)
    if Q0 is None:
        return 0.0
    (k, fr), X, D = run(Q0)
    return -fr
adv = {}
for d in (6, 8, 16):
    best = (0, None)
    nrest = 2 if QUICK else (4 if d < 16 else 2)
    for r in range(nrest):
        if r == 0:   # start near the coordinate plane
            Bc = np.zeros((d, d)); Bc[1, 0] = 1; Bc[0, 1] = -1
            x0 = (Bc - Bc.T)[np.triu_indices(d, 1)] * 0.5 + 0.05 * rng.standard_normal(d * (d - 1) // 2)
        else:
            x0 = rng.standard_normal(d * (d - 1) // 2)
        res = minimize(neg_steps, x0, args=(d,), method='Nelder-Mead',
                       options={'maxiter': (800 if QUICK else (3000 if d < 16 else 2500)), 'xatol': 1e-7, 'fatol': 1e-6, 'adaptive': True})
        if -res.fun > best[0]:
            best = (-res.fun, res.x)
    B = unit_skew_from(best[1], d); Q0, c = boundary_start(B)
    (k, fr), X, D = run(Q0)
    th = np.sort(angles(Q0))[::-1]
    P0, _, _ = nearest_signed_perm(Q0)
    adv[d] = (k, fr)
    print(f"  d={d:2d}: adversarial worst steps {k} (frac {fr:.4f}); start angles(deg) {np.round(np.degrees(th[:6]), 3)}; "
          f"d_F(Q0,P0) = {dF(Q0, P0):.6f}   [{time.time()-t0:.0f}s]")

# ---------------------------------------------------------------------------------------------
print("=== 6. FP32 run, d = 8 (1-plane 39.15 deg with 8e-6 off-manifold perturbation, and boundary 39.2296 deg) ===")
d = 8
for th in (np.radians(39.15), 0.5 * np.arcsin(np.sqrt(ENTRY))):
    Q0, _ = coord_planes_rot(d, [th])
    K = sym(rng.standard_normal((d, d))); K *= 4e-6 / np.linalg.norm(K)
    X0 = Q0 @ (np.eye(d) + K)
    for dt in (np.float64, np.float32):
        (k, fr), X, D = run(X0, dtype=dt)
        Xd = X.astype(np.float64)
        print(f"  theta0={np.degrees(th):.4f} deg dtype={dt.__name__}: steps {k}, dperp(X0)={dperp(X0):.2e}, "
              f"final dperp={dperp(Xd):.3e}, final Delta4={delta4(Xd):.6f}")
    # continue FP32 iteration for many steps to see the defect floor
    X = X0.astype(np.float32); dps = []
    for kk in range(400):
        X = regen_step(X, schedule_S(kk) or H[2], MU, 1, np.float32)
        dps.append(dperp(X.astype(np.float64)))
    print(f"    FP32 defect floor over 400 steps: median {np.median(dps):.2e}, max(last 300) {np.max(dps[100:]):.2e}")
print(f"done [{time.time()-t0:.0f}s]")
