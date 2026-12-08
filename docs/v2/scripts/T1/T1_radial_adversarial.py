"""Chapter 1, script (a): adversarial minimisation of R(s;Om) - g(phi) over unit Om in so(d),
d = 3..16, on a phi grid in (0, pi/2]; plus the sharp conjecture R >= R_coord = sin(4phi)/(2sqrt2).

R(s;Om) = mu^{-1} dE_disc/ds along U(s) = exp(s Om), ||Om||_F = 1, s = sqrt2 phi  (mu = 1).
Theorem 1.5 claims  R >= g(phi) = sqrt2 (cos^3 phi sin phi - phi sin^2 phi)  for 0 <= phi <= pi/2.
Conjecture 1.23 (v1.1 (3.27) generalised) claims R >= R_coord(phi) for 0 <= phi <= pi/8 (tested up to pi/4).

Optimiser: L-BFGS-B with exact analytic gradient (Frechet derivative of expm), several start types
(coordinate-plane perturbations, Gaussian, oblique multi-plane, equal-angle multi-plane, multi coordinate planes).
Run: OMP_NUM_THREADS=1 python3 -I T1_radial_adversarial.py
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # keep the script directory and the cwd free of __pycache__
import numpy as np
from scipy.optimize import minimize
from T1lib import (SQ2, g, R_coord, radial, radial_and_grad_x, rand_skew, coord_plane, skew2vec, vec2skew,
                   unit, rot_angles)

PHI_OPT = 0.37749011544419500881
PHI_CRIT = 0.69847073400894277074
rng = np.random.default_rng(20261207)


def minimise_R(d, s, target, starts):
    """min over unit Om of R(s;Om) - target; returns (best value, best Om)."""
    best, bestOm = np.inf, None
    for x0 in starts:
        res = minimize(lambda x: radial_and_grad_x(x, d, s), x0, jac=True, method="L-BFGS-B",
                       options={"maxiter": 400, "gtol": 1e-11, "ftol": 1e-15})
        Om = unit(vec2skew(res.x, d))
        val = radial(Om, s) - target
        if val < best:
            best, bestOm = val, Om
    return best, bestOm


def start_list(d, nrand):
    st = []
    J = coord_plane(d, 0, 1) * SQ2
    for _ in range(2):
        st.append(skew2vec(J + 0.3 * vec2skew(rng.standard_normal(d * (d - 1) // 2), d)))
    kinds = ["gauss", "planes", "equal", "coord_multi"]
    for i in range(nrand):
        st.append(skew2vec(rand_skew(rng, d, kinds[i % len(kinds)])))
    return st


def describe(Om):
    ang = rot_angles(np.eye(Om.shape[0]) + 0 * Om)  # placeholder (unused)
    ev = np.sort(np.abs(np.linalg.eigvals(Om).imag))[::-1][0::2]
    nplanes = int(np.sum(ev > 1e-3))
    # coordinate-ness of the dominant plane: max |entry| of Om relative to 1/sqrt2
    coord = np.max(np.abs(Om)) * SQ2
    return nplanes, ev[0], coord


phi_grid = [0.05, 0.15, 0.25, PHI_OPT, np.pi / 8, 0.5, 0.6, PHI_CRIT, np.pi / 4, 1.0, 1.3, np.pi / 2]
t0 = time.time()
print("Part A: min over unit Om of R(sqrt2 phi; Om) - g(phi)   [Theorem 1.5 claims >= 0]")
print(f"{'d':>3s} {'#starts':>7s} {'min margin':>12s} {'at phi':>8s} {'margin@phi_opt':>15s} {'margin@pi/8':>12s}"
      f" {'minimiser@phi_opt (#planes, theta_1, max|Om|*sqrt2)':>52s}")
overall = np.inf
for d in range(3, 17):
    nrand = 8 if d <= 8 else (5 if d <= 12 else 3)
    worst, worst_phi, rec = np.inf, None, {}
    for phi in phi_grid:
        s = SQ2 * phi
        val, Om = minimise_R(d, s, g(phi), start_list(d, nrand))
        rec[phi] = (val, Om)
        if val < worst:
            worst, worst_phi = val, phi
    overall = min(overall, worst)
    npl, th1, co = describe(rec[PHI_OPT][1])
    print(f"{d:3d} {nrand + 2:7d} {worst:12.3e} {worst_phi:8.4f} {rec[PHI_OPT][0]:15.6e} {rec[np.pi / 8][0]:12.6e}"
          f"   ({npl}, {th1:.6f}, {co:.6f})")
    sys.stdout.flush()
print(f"overall min of R - g over d=3..16 and the phi grid: {overall:.3e}   (time {time.time() - t0:.1f}s)")
print("coordinate-plane values R_coord - g at the grid:",
      " ".join(f"{R_coord(p) - g(p):.3e}" for p in phi_grid))

print("\nPart B: sharp conjecture  min over unit Om of R - R_coord(phi)  (coordinate planes minimise R?)")
phi_grid_B = [0.05, 0.15, 0.25, 0.35, np.pi / 8, 0.5, 0.6, 0.7, np.pi / 4 - 1e-3]
print(f"{'d':>3s} " + " ".join(f"{p:>10.4f}" for p in phi_grid_B))
worstB = {p: np.inf for p in phi_grid_B}
for d in [3, 4, 5, 6, 8, 10, 12, 16]:
    nrand = 8 if d <= 8 else 4
    row = []
    for phi in phi_grid_B:
        s = SQ2 * phi
        val, Om = minimise_R(d, s, R_coord(phi), start_list(d, nrand))
        row.append(val)
        worstB[phi] = min(worstB[phi], val)
    print(f"{d:3d} " + " ".join(f"{v:10.2e}" for v in row))
    sys.stdout.flush()
print("worst over d:", " ".join(f"{worstB[p]:.2e}" for p in phi_grid_B))
print(f"(total time {time.time() - t0:.1f}s)")

print("\nPart C: random sampling (no optimisation), 4000 directions per d, phi uniform in (0, pi/2]")
for d in [3, 6, 9, 12, 16]:
    mins = np.inf
    minsB = np.inf
    for i in range(4000):
        Om = rand_skew(rng, d, ["gauss", "planes", "equal", "coord_multi", "near_coord"][i % 5])
        phi = rng.uniform(1e-3, np.pi / 2)
        R = radial(Om, SQ2 * phi)
        mins = min(mins, R - g(phi))
        if phi <= np.pi / 8:
            minsB = min(minsB, R - R_coord(phi))
    print(f"  d={d:2d}: min (R - g) = {mins:.3e};  min (R - R_coord) over phi<=pi/8 = {minsB:.3e}")
print(f"(total time {time.time() - t0:.1f}s)")
