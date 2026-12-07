"""Integrate the pure V_disc gradient flow (eta=mu=1) from oblique starting points with
d_max(U0) close to pi/4 on SO(6) and check (a) convergence to I, (b) the integrated
coordinate-plane bound tan(2 d_max(t)) <= exp(-t) tan(2 d_max(0))."""
import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp

def skew(X): return 0.5*(X - X.T)

def dmax(U):
    return np.max(np.abs(np.angle(np.linalg.eigvals(U))))

def rhs(t, y, d):
    U = y.reshape(d, d)
    M = U.T @ (U**3)
    return (U @ skew(M)).ravel()

rng = np.random.default_rng(99)
d = 6
worst_ratio = 0; n_bad_basin = 0; n = 0
for trial in range(300):
    A = rng.standard_normal((d, d)); A = A - A.T
    # random rank: sometimes single oblique plane
    if trial % 3 == 0:
        a = rng.standard_normal(d); b = rng.standard_normal(d)
        a /= np.linalg.norm(a); b -= (a@b)*a; b /= np.linalg.norm(b)
        A = np.outer(b, a) - np.outer(a, b)
    nrm = np.max(np.abs(np.linalg.eigvals(A).imag))
    t0 = rng.uniform(0.6, 0.784)
    A = A/nrm*t0
    U0 = expm(A)
    ts = np.linspace(0, 6, 61)
    sol = solve_ivp(rhs, (0, 6), U0.ravel(), t_eval=ts, args=(d,), rtol=1e-10, atol=1e-12, method='DOP853')
    dm = np.array([dmax(sol.y[:, k].reshape(d, d)) for k in range(len(ts))])
    bound = np.arctan(np.exp(-ts)*np.tan(2*dm[0]))/2
    ratio = np.max(dm - bound)
    worst_ratio = max(worst_ratio, ratio)
    if dm[-1] > 1e-2: n_bad_basin += 1
    n += 1
print(f"trials={n}, max over trials/time of [d_max(t) - coord-plane bound] = {worst_ratio:+.3e} (<=0 means hypothesis holds)")
print(f"trials not converged to identity by t=6: {n_bad_basin}")
