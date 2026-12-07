"""Robustness of the post-bifurcation pattern (number of collapsed edges) for corridor B (L=6, D2=10)
and C (L=4, D2=6) under q-space gradient flow with annealing 0.40 -> 0.018; plus a barrier check."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize

def sig(q): return 1 / (1 + np.exp(-q))
def grad_q(q, mu, D2, wmin, dw, q0, c=1.0):
    wt = sig(q); w = wmin + dw * wt; S = np.sum(1 / w)
    return (c**2 * D2 / (2 * S**2 * w**2) * dw + mu * (q - q0)) * wt * (1 - wt)
def energy_w(w, mu, D2, wmin, dw, q0, c=1.0):
    wt = (w - wmin) / dw; wt0 = sig(q0)
    KL = wt * np.log(wt / wt0) + (1 - wt) * np.log((1 - wt) / (1 - wt0))
    return c**2 * D2 / (2 * np.sum(1 / w)) + mu * np.sum(KL)

def run(L, D2, wmin, wt0, seed, noise, nmu, T):
    dw = 1 - wmin; q0 = np.log(wt0 / (1 - wt0))
    rng = np.random.default_rng(seed)
    q = q0 + noise * rng.standard_normal(L)
    for mu in np.geomspace(0.40, 0.018, nmu):
        q = solve_ivp(lambda t, z: -grad_q(z, mu, D2, wmin, dw, q0), (0, T), q, method='LSODA', rtol=1e-9, atol=1e-12).y[:, -1]
    return wmin + dw * sig(q)

for (name, L, D2) in [('C', 4, 6.0), ('B', 6, 10.0)]:
    for (wmin, wt0) in [(1e-4, 0.88), (1e-3, 0.5)]:
        for (noise, nmu, T) in [(1e-3, 40, 5e3), (1e-1, 40, 5e3), (1e-2, 200, 1e3), (1e-2, 20, 1e5)]:
            counts = {}
            for seed in range(8):
                w = run(L, D2, wmin, wt0, seed, noise, nmu, T)
                k = int(np.sum(w < 0.05)); counts[k] = counts.get(k, 0) + 1
            print(f"{name} wmin={wmin} wt0={wt0} noise={noise} n_mu={nmu} T/step={T:g}: collapsed-edge counts {counts}")

# barrier check for the 2-collapse state of B at mu = 0.018 (wmin=1e-4, wt0=0.88):
wmin, dw, q0, mu, D2 = 1e-4, 1 - 1e-4, np.log(0.88 / 0.12), 0.018, 10.0
def relax(w_fixed_first):   # minimise over the other 5 edges with edge 0 held at w_fixed_first; start from 1 collapsed + 4 open
    def f(z):
        w = np.concatenate([[w_fixed_first], wmin + dw * sig(z)])
        return energy_w(w, mu, D2, wmin, dw, q0)
    z0 = np.array([-60.0] + [q0] * 4)
    r = minimize(f, z0, method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-14, 'maxiter': 40000, 'maxfev': 40000})
    return r.fun
print("\nEnergy along re-opening path of one collapsed edge in B's 2-collapse state (other collapsed edge kept collapsed):")
for wt1 in [1e-12, 1e-8, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.1, 0.5, 0.88]:
    w1 = wmin + dw * wt1
    print(f"   w_1 = {w1:.6g}: E_min(others) = {relax(w1):.6f}")
