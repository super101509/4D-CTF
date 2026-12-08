"""VD-4b: random search for h in SO(d) \\ B_d^+ with f(h U h^T) = f(U) for 30 Haar U (f = sum U_ab^4), d = 6, 8.
Also checks the two-sided condition f(g U h^T) = f(U) with g = h (conjugation) after fixing g h^T = I WLOG
(U = I forces g h^T in B_d^+; left-multiplying by that element reduces the two-sided problem to conjugation)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.stats import special_ortho_group
from scipy.linalg import expm
from scipy.optimize import minimize

rng = np.random.default_rng(11)


def f4(U):
    return np.sum(U ** 4)


for d in [6, 8]:
    Us = [special_ortho_group.rvs(d, random_state=rng) for _ in range(30)]
    fU = np.array([f4(U) for U in Us])
    B = []
    for a in range(d):
        for b in range(a + 1, d):
            X = np.zeros((d, d)); X[a, b] = 1; X[b, a] = -1; B.append(X)
    B = np.array(B)
    zeros, nonmono_best = 0, np.inf
    for start in range(20):
        x0 = rng.standard_normal(len(B)) * 2

        def obj(x):
            h = expm(np.tensordot(x, B, 1))
            return sum((f4(h @ U @ h.T) - fu) ** 2 for U, fu in zip(Us, fU))

        res = minimize(obj, x0, method='L-BFGS-B', options={'maxiter': 3000, 'ftol': 1e-16, 'gtol': 1e-12})
        h = expm(np.tensordot(res.x, B, 1))
        mono = np.allclose(np.sort(np.abs(h).ravel())[-d:], 1, atol=1e-5)
        if res.fun < 1e-12:
            zeros += 1
            assert mono, "found non-monomial stabiliser element!"
        elif not mono:
            nonmono_best = min(nonmono_best, res.fun)
    print(f" d={d}: 20 random starts: {zeros} reached objective < 1e-12 (all monomial); best non-monomial objective = {nonmono_best:.3e}")
