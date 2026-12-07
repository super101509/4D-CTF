"""Post-bifurcation, careful version: q-space gradient flow (paper's (3.12): qdot = -eta grad_q E),
analytic Hessian in w-space at the end state, long final relaxation."""
import numpy as np
from scipy.integrate import solve_ivp

def sig(q): return 1 / (1 + np.exp(-q))

def grad_q(q, mu, D2, wmin, dw, q0, c=1.0):
    wt = sig(q); w = wmin + dw * wt
    S = np.sum(1 / w)
    return (c**2 * D2 / (2 * S**2 * w**2) * dw + mu * (q - q0)) * wt * (1 - wt)

def energy(q, mu, D2, wmin, dw, q0, c=1.0):
    wt = sig(q); w = wmin + dw * wt; wt0 = sig(q0)
    KL = wt * np.log(wt / wt0) + (1 - wt) * np.log((1 - wt) / (1 - wt0))
    return c**2 * D2 / (2 * np.sum(1 / w)) + mu * np.sum(KL)

def hess_w(q, mu, D2, wmin, dw, q0, c=1.0):
    wt = sig(q); w = wmin + dw * wt; S = np.sum(1 / w)
    H = c**2 * D2 * (np.outer(w**-2, w**-2) / S**3 - np.diag(w**-3) / S**2)
    H += np.diag(mu / (dw**2 * wt * (1 - wt)))
    return H

def grad_w(q, mu, D2, wmin, dw, q0, c=1.0):
    wt = sig(q); w = wmin + dw * wt; S = np.sum(1 / w)
    return c**2 * D2 / (2 * S**2 * w**2) + mu * (q - q0) / dw

def run(L, D2, wmin, wt0, seed, noise=1e-3, mus=np.geomspace(0.40, 0.018, 40), T=5e3, Tfinal=1e8):
    dw = 1 - wmin; q0 = np.log(wt0 / (1 - wt0))
    rng = np.random.default_rng(seed)
    q = q0 + noise * rng.standard_normal(L)
    hist = []
    for mu in mus:
        sol = solve_ivp(lambda t, z: -grad_q(z, mu, D2, wmin, dw, q0), (0, T), q, method='LSODA', rtol=1e-10, atol=1e-13)
        q = sol.y[:, -1]
        hist.append(int(np.sum(wmin + dw * sig(q) < 0.05)))
    mu = mus[-1]
    sol = solve_ivp(lambda t, z: -grad_q(z, mu, D2, wmin, dw, q0), (0, Tfinal), q, method='LSODA', rtol=1e-10, atol=1e-13)
    q = sol.y[:, -1]
    w = wmin + dw * sig(q)
    ev = np.linalg.eigvalsh(hess_w(q, mu, D2, wmin, dw, q0))
    return w, ev, np.max(np.abs(grad_w(q, mu, D2, wmin, dw, q0))), hist, energy(q, mu, D2, wmin, dw, q0)

for (wmin, wt0) in [(1e-4, 0.88), (1e-3, 0.5)]:
    for (name, L, D2) in [('C', 4, 6.0), ('B', 6, 10.0)]:
        for seed in range(3):
            w, ev, g, hist, E = run(L, D2, wmin, wt0, seed)
            print(f"wmin={wmin} wt0={wt0} {name} seed{seed}: final w={np.round(np.sort(w),5)}  E={E:.5f}  max|grad_w|={g:.1e}  "
                  f"Hess eig range=[{ev.min():+.3e},{ev.max():+.3e}]  collapsed-count history (every 8th mu)={hist[::8]}")
