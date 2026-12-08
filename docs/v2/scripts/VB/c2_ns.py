"""VB-2: Newton-Schulz polar step R_NS(Y) = Y(3I - Y^T Y)/2.
 - exact identity R^T R - I = -(1/4) E^2 (3I - E), E = Y^T Y - I (symbolic + numeric)
 - delta_perp,+ <= ((3+delta_2)/4) delta_perp^2  (and the sharper delta_2(3+delta_2)/4 * delta_perp)
 - det sign / polar factor preserved for singular values in (0, sqrt3); behaviour at / above sqrt3
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import sympy as sp
from scipy.optimize import minimize
from vb_lib import *

rng = np.random.default_rng(2024)

print("=== identity (symbolic, generic 3x3 Y) ===")
Ys = sp.Matrix(3, 3, sp.symbols('y0:9'))
E = Ys.T * Ys - sp.eye(3)
R = Ys * (3 * sp.eye(3) - Ys.T * Ys) / 2
D = sp.expand(R.T * R - sp.eye(3) + E * E * (3 * sp.eye(3) - E) / 4)
print("R^T R - I + E^2(3I-E)/4 == 0:", all(x == 0 for x in D))

print("=== identity (numeric) and bounds ===")
worst_id = 0; worst_b = 0; worst_sharp = 0
for d in range(2, 17):
    for s in (1e-6, 1e-3, 0.1, 0.5, 1.0, 2.0):
        for _ in range(30):
            Y = rand_SO(d, rng) @ (np.eye(d) + s * sym(rng.standard_normal((d, d))) / np.sqrt(d))
            E = Y.T @ Y - np.eye(d)
            R = RNS(Y)
            res = R.T @ R - np.eye(d) + 0.25 * E @ E @ (3 * np.eye(d) - E)
            worst_id = max(worst_id, np.max(np.abs(res)) / max(1.0, np.max(np.abs(E)) ** 3))
            dp = np.linalg.norm(E, 'fro'); d2v = np.linalg.norm(E, 2)
            dpp = dperp(R)
            if dp > 0:
                worst_b = max(worst_b, dpp / ((3 + d2v) / 4 * dp ** 2))
                worst_sharp = max(worst_sharp, dpp / (d2v * (3 + d2v) / 4 * dp))
print(f"max rel identity residual {worst_id:.2e}; max delta_perp,+ / ((3+delta_2)/4 delta_perp^2) = {worst_b:.9f}; "
      f"sharper max delta_perp,+/(delta_2(3+delta_2)/4 delta_perp) = {worst_sharp:.9f}")
# adversarial in eigenvalue space: delta_perp,+ = (1/4) sqrt(sum e^4 (3-e)^2) depends only on e_i
def negb(e):
    dp = np.sqrt(np.sum(e ** 2)); d2v = np.max(np.abs(e))
    if dp == 0:
        return 0.0
    return -(0.25 * np.sqrt(np.sum(e ** 4 * (3 - e) ** 2))) / ((3 + d2v) / 4 * dp ** 2)
best = 0; arg = None
for k in (1, 2, 3, 5, 8, 16):
    for _ in range(40):
        e0 = rng.uniform(-1, 3, size=k)
        res = minimize(negb, e0, method='Nelder-Mead', options={'maxiter': 5000, 'xatol': 1e-12, 'fatol': 1e-14})
        if -res.fun > best:
            best, arg = -res.fun, res.x
print(f"adversarial (eigenvalues e_i of E, any sign/size) sup ratio = {best:.12f} at e = {np.round(arg, 6)}; "
      f"equality iff E has one nonzero eigenvalue e<=0 (|3-e| = 3+|e|)")

print("=== det sign / polar factor preservation ===")
def make_Y(sig, rng):
    d = len(sig)
    U = rand_SO(d, rng); V = rand_SO(d, rng)
    return U @ np.diag(sig) @ V.T, U @ V.T
mx_polar = 0; det_ok = True
for d in (2, 3, 6, 8, 16):
    for _ in range(300):
        sig = rng.uniform(1e-3, np.sqrt(3) - 1e-3, size=d)
        Y, Qy = make_Y(sig, rng)
        R = RNS(Y)
        Qr = polar(R)
        mx_polar = max(mx_polar, np.max(np.abs(Qr - Qy)))
        det_ok &= np.sign(np.linalg.det(R)) == np.sign(np.linalg.det(Y))
print(f"sigma in (0,sqrt3): max |polar(R_NS(Y)) - polar(Y)| = {mx_polar:.2e}; det sign preserved in all trials: {det_ok}")
f = lambda s: s * (3 - s * s) / 2
print("scalar map f(s)=s(3-s^2)/2: f(sqrt3)=%.3g, f(2)=%.3g, f(sqrt5)=%.6f, f(-sqrt5)=%.6f, f(2.5)=%.3f" %
      (f(np.sqrt(3)), f(2.0), f(np.sqrt(5)), f(-np.sqrt(5)), f(2.5)))
d = 4
for s_bad in (np.sqrt(3), 1.9, 2.1, 2.3):
    sig = np.array([s_bad, 1.0, 1.0, 1.0])
    Y, Qy = make_Y(sig, rng)
    R = RNS(Y)
    sv = np.linalg.svd(R, compute_uv=False)
    try:
        Qr = polar(R); dpol = np.max(np.abs(Qr - Qy))
    except Exception:
        dpol = np.nan
    print(f"  one singular value {s_bad:.4f}: det(Y)={np.linalg.det(Y):+.4f} det(R_NS)={np.linalg.det(R):+.4e}, "
          f"min sv(R)={sv.min():.3e}, ||polar(R)-polar(Y)||_max={dpol:.3f}")
# iterate NS from sigma above sqrt3: converges to the flipped polar factor; above sqrt5 diverges
for s0 in (1.8, 2.2, np.sqrt(5) - 1e-9, 2.3):
    s = s0
    traj = []
    for k in range(30):
        s = f(s)
        traj.append(s)
        if abs(s) > 1e6:
            break
    print(f"  NS scalar iteration from {s0:.6f}: after {len(traj)} its -> {traj[-1]:+.6g}")
# Two singular values above sqrt3 -> det sign preserved but polar factor changed
sig = np.array([1.9, 2.0, 1.0, 1.0]); Y, Qy = make_Y(sig, rng); R = RNS(Y)
print(f"  two singular values above sqrt3: sign det Y={np.sign(np.linalg.det(Y)):+.0f}, sign det R={np.sign(np.linalg.det(R)):+.0f}, "
      f"||polar(R)-polar(Y)||_F={np.linalg.norm(polar(R)-Qy):.3f}")
print("  sigma<sqrt3 <=> e=sigma^2-1<2; a sufficient spectral condition is delta_2(Y) < 2 (e.g. delta_perp < 2).")
