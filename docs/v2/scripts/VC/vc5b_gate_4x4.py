"""
VC-5b: Stage-1 exactness vs. the non-monomial 4 (+) 4 classes at d_m = 8.

(1) Schur-orthogonality argument (proved in derivations): if a homomorphism R : S5 -> SO(d) has no 4+
    constituent, a linear 1-of-5 readout argmax_k w_k^T R_g v cannot be exact on all 120 tokens
    (the summed margin is identically 0).  Checked here by maximising the worst margin over random
    readouts for 1+ + 5+, 1+ + 1- + 4-, 2*4-, and showing that 1+ + 1- + 4+, 2*4+ and 4+ + 4- admit
    exact readouts.
(2) For the classes 2*4+ and 4+ + 4- (non-monomial, floor 0.628647) uniform C_skew = 1.5 I (no kernel),
    so the "Q4 / Q_comp" split assumed by Thm A.2 does not exist; we report what the readiness
    statistic min_n sigma_min(Q4^T R_n Q4) gives when Q4 is taken as the top-4 eigenvectors.
"""
import os, sys
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s5lib import ELEMS, rep_from_spec
from floorlib import haar
from vc3_floors import parse_spec

rng = np.random.default_rng(41)
labels = np.array([p[0] for p in ELEMS])


def worst_margin(params, R, d):
    W = params[: 5 * d].reshape(5, d)
    v = params[5 * d:]
    v = v / (np.linalg.norm(v) + 1e-12)
    W = W / (np.linalg.norm(W) + 1e-12)
    L = np.einsum("kd,nde,e->nk", W, R, v)
    true = L[np.arange(120), labels]
    L2 = L.copy()
    L2[np.arange(120), labels] = -np.inf
    return np.min(true - L2.max(axis=1))


def best_readout(name, starts=20):
    R = rep_from_spec(parse_spec(name))
    d = R.shape[-1]
    Q = haar(d, rng)
    R = np.einsum("ij,njk,lk->nil", Q, R, Q)
    best = -1e9
    for _ in range(starts):
        x0 = rng.standard_normal(6 * d)
        # smooth surrogate: soft-min of margins
        def f(x):
            W = x[: 5 * d].reshape(5, d); v = x[5 * d:]
            v = v / (np.linalg.norm(v) + 1e-12); W = W / (np.linalg.norm(W) + 1e-12)
            L = np.einsum("kd,nde,e->nk", W, R, v)
            true = L[np.arange(120), labels]
            m = true[:, None] - L
            m[np.arange(120), labels] = np.inf
            m = m.min(axis=1)
            return np.log(np.sum(np.exp(-50 * m))) / 50
        r = minimize(f, x0, method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-8, "fatol": 1e-10})
        r = minimize(f, r.x, method="BFGS")
        best = max(best, worst_margin(r.x, R, d))
    return best


print("(1) best worst-case margin of a linear 1-of-5 readout (label g(0)); > 0 means 120/120 exact possible")
for name in ("1+ + 1- + 4+", "1+ + 5+", "1+ + 1- + 4-", "2*4+", "4+ + 4-", "2*4-"):
    print("   %-14s best worst margin = %+.4f" % (name, best_readout(name)))

print("(2) C_skew and the readiness statistic on the non-monomial 4(+)4 classes (random orthonormal bases)")
for name in ("2*4+", "4+ + 4-", "3*1+ + 1- + 4+"):
    R0 = rep_from_spec(parse_spec(name))
    for t in range(3):
        Q = haar(8, rng)
        R = np.einsum("ij,njk,lk->nil", Q, R0, Q)
        C = np.zeros((8, 8))
        for Rn in R:
            S = Rn - Rn.T
            C += S.T @ S / 120
        ev, V = np.linalg.eigh(C)
        Q4 = V[:, -4:]
        smin = min(np.linalg.svd(Q4.T @ Rn @ Q4, compute_uv=False).min() for Rn in R)
        print("   %-14s basis #%d: C_skew eigenvalues %s ; min_n sigma_min(Q4^T R_n Q4) = %.3f"
              % (name, t, np.round(ev, 3), smin))
