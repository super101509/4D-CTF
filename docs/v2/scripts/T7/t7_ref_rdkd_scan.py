"""Chapter 7, section 7.3 -- referee check of the explicit RDKD step-size theorem on quadratic energies.

R10 in t7_ref_dynamics.py samples h only at f*h* with f in {0.05, 0.25, 0.5, 0.75, 1}.  This script
  S1. scans the whole interval (0, h*] on a 64-point grid (f = k/64) for 600 fresh random instances
      (n = 1..6, K SPD with cond <= 1e4, m in [0.1, 10], Gamma SPD, gyroscope scale 1e-2..1e2) and
      re-evaluates every instance whose double-precision worst-case growth exceeds 1 at its arg-max h
      with 40-digit arithmetic (mpmath);
  S2. maximises rho(h) - 1 adversarially (Nelder-Mead over log-parameters; (a) f free in (0, 1), (b) f = 1)
      for n = 1 and n = 2 (with gyroscope), 24 starts each, and re-evaluates the best points with 40 digits.
rho(h) = lambda_max(Q^{-1/2} Phi^T Q Phi Q^{-1/2}), Q = diag(K, M), is the worst one-step growth of
L = x^T K x / 2 + v^T M v / 2 over all states; the theorem asserts rho(h) <= 1 for h <= h*.
Run: OMP_NUM_THREADS=1 python3 -I t7_ref_rdkd_scan.py   (about 1-2 minutes, prints to stdout only)
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # no __pycache__ next to the scripts or in the cwd
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402
from t7_ref_dynamics import rdkd_map, growth, growth_mp, rand_spd  # noqa: E402


def hstar_of(K, m, Gam):
    mh = np.sqrt(m)
    lM = np.linalg.eigvalsh(K / np.outer(mh, mh)).max()
    nu = np.linalg.eigvalsh(Gam / np.outer(mh, mh)).min()
    return min(nu / lM, 1.0 / np.sqrt(2.0 * lM))


def s1():
    print("=" * 78)
    print("S1. dense scan of (0, h*]: f = k/64, k = 1..64, 600 random instances")
    rng = np.random.default_rng(2026)
    fs = np.arange(1, 65) / 64.0
    worst, worst_rel, n_pos, mp_max = -np.inf, -np.inf, 0, -np.inf
    t0 = time.time()
    for trial in range(600):
        n = int(rng.integers(1, 7))
        K = rand_spd(n, rng, 1e-2, 1e2)
        m = np.exp(rng.uniform(np.log(0.1), np.log(10.0), n))
        Gam = rand_spd(n, rng, 1e-3, 1e1)
        A = rng.standard_normal((n, n)) * np.exp(rng.uniform(np.log(0.01), np.log(100.0)))
        Gs = (A - A.T) / 2
        hs = hstar_of(K, m, Gam)
        g = np.array([growth(rdkd_map(K, m, Gam, Gs, f * hs), K, m) for f in fs])
        k = int(np.argmax(g))
        worst = max(worst, g[k] - 1.0)
        if g[k] > 1.0:
            n_pos += 1
            mp_max = max(mp_max, float(growth_mp(K, m, Gam, Gs, fs[k] * hs, dps=40) - 1))
    print(f"  double precision: max_(instances, f) rho - 1 = {worst:+.2e}; instances with rho > 1 somewhere: {n_pos}")
    print(f"  those instances re-evaluated at their arg-max h with 40 digits: max rho - 1 = {mp_max:+.3e}"
          f"  ({time.time() - t0:.1f} s)")


def unpack(z, n):
    k = np.exp(z[0:n])
    m = np.exp(z[n:2 * n])
    g = np.exp(z[2 * n:3 * n])
    f = 1.0 / (1.0 + np.exp(-z[3 * n]))              # f in (0, 1)
    gy = z[3 * n + 1] if n > 1 else 0.0
    K = np.diag(k)
    Gam = np.diag(g)
    Gs = np.zeros((n, n))
    if n > 1:
        Gs[0, 1], Gs[1, 0] = gy, -gy
    return K, m, Gam, Gs, f


def s2():
    print("=" * 78)
    print("S2. adversarial maximisation of rho(h) - 1 over (K, m, Gamma, gyroscope) (Nelder-Mead, 24 starts)")
    print("    (a) h = f h* with f free in (0, 1): the optimiser drives f -> 0, where rho -> 1 trivially;")
    print("    (b) h = h* exactly (f = 1): the informative test of the bound at its end point.")
    rng = np.random.default_rng(77)
    for mode in ("a", "b"):
        for n in (1, 2):
            best_val, best_z = -np.inf, None
            dim = 3 * n + 1 + (1 if n > 1 else 0)
            t0 = time.time()
            for start in range(24):
                z0 = np.concatenate([rng.uniform(-4, 4, 3 * n), [rng.uniform(-3, 3)],
                                     rng.uniform(-3, 3, dim - 3 * n - 1)])

                def obj(z):
                    if np.any(np.abs(z[:3 * n]) > 9):
                        return 1.0
                    K, m, Gam, Gs, f = unpack(z, n)
                    if mode == "b":
                        f = 1.0
                    hs = hstar_of(K, m, Gam)
                    return -(growth(rdkd_map(K, m, Gam, Gs, f * hs), K, m) - 1.0)
                res = minimize(obj, z0, method="Nelder-Mead", options=dict(maxiter=1500, xatol=1e-10, fatol=1e-18))
                if -res.fun > best_val:
                    best_val, best_z = -res.fun, res.x
            K, m, Gam, Gs, f = unpack(best_z, n)
            if mode == "b":
                f = 1.0
            hs = hstar_of(K, m, Gam)
            mp_val = float(growth_mp(K, m, Gam, Gs, f * hs, dps=40) - 1)
            mh = np.sqrt(m)
            lM = np.linalg.eigvalsh(K / np.outer(mh, mh)).max()
            nu = np.linalg.eigvalsh(Gam / np.outer(mh, mh)).min()
            print(f"  ({mode}) n={n}: best double-precision rho - 1 = {best_val:+.2e} at f = h/h* = {f:.4f};"
                  f" same point at 40 digits: {mp_val:+.3e}; there h* = {hs:.2e}, nu = {nu:.2e}, l_M = {lM:.2e},"
                  f" h*/(1/sqrt(l_M)) = {hs * np.sqrt(lM):.2e}  ({time.time() - t0:.1f} s)")


def main():
    t0 = time.time()
    s1()
    s2()
    print(f"runtime {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
