"""VD-4c: numerical checks of the ingredients of the proof that the two-sided stabiliser of f(U) = sum_ab U_ab^4 in
SO(d) x SO(d) is B_d^+ x B_d^+ for d >= 3 (see derivations), plus explicit gauge breaking by the comp-sector
anchor term (fixed U^base) and the three-body cell term (fixed vectors e_{a,r}).

(i)   Taylor expansion: f(exp(tY)) = d + 2 t^2 tr(Y^2) + t^4 [tr(Y^4)/6 + Q(Y)] + O(t^6),
      Q(Y) = (3/2) sum_a r_a^2 + sum_{a != b} Y_ab^4,  r_a = sum_b Y_ab^2.
(ii)  Lemma: on the sphere ||Y||_F^2 = 2, max Q = 5, attained exactly at +-E_ab (single coordinate-plane generator).
(iii) Anchor E = -(1/2) ln det(c I + sym(U^T U_b)) and cell factor <phi, e> under gauge transformations.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm
from scipy.stats import special_ortho_group

rng = np.random.default_rng(7)


def f4(U):
    return np.sum(U ** 4)


def Q(Y):
    r = np.sum(Y * Y, axis=1)
    off = Y ** 4
    return 1.5 * np.sum(r * r) + np.sum(off) - np.sum(np.diag(off))


def rand_skew(d):
    A = rng.standard_normal((d, d))
    Y = A - A.T
    return Y * np.sqrt(2.0) / np.linalg.norm(Y)       # ||Y||_F^2 = 2


print("=== (i) quartic Taylor coefficient of f(exp(tY)) ===")
for d in [3, 4, 6, 8]:
    Y = rand_skew(d)
    out = []
    for t in [0.2, 0.1, 0.05]:
        F = f4(expm(t * Y))
        model = d + 2 * t ** 2 * np.trace(Y @ Y) + t ** 4 * (np.trace(np.linalg.matrix_power(Y, 4)) / 6 + Q(Y))
        out.append((F - model) / t ** 6)
    print(f" d={d}: (f - quartic model)/t^6 at t=0.2,0.1,0.05 = {np.round(out, 4)}  (bounded -> remainder is O(t^6))")

print("\n=== (ii) max of Q on ||Y||_F^2 = 2 (projected gradient ascent from random starts) ===")


def gradQ(Y):
    r = np.sum(Y * Y, axis=1)
    g = 1.5 * 2 * (r[:, None] * 2 * Y) + 4 * Y ** 3
    g = g - np.diag(np.diag(g))
    G = 0.5 * (g - g.T)
    return G


for d in [3, 4, 5, 6, 8, 16]:
    best, best_Y, vals = -np.inf, None, []
    for s in range(200):
        Y = rand_skew(d)
        for it in range(3000):
            Y = Y + 0.05 * gradQ(Y)
            Y = Y * np.sqrt(2.0) / np.linalg.norm(Y)
        q = Q(Y)
        vals.append(q)
        if q > best:
            best, best_Y = q, Y.copy()
    nz = np.sum(np.abs(best_Y) > 1e-6)
    samp = max(Q(rand_skew(d)) for _ in range(20000))
    print(f" d={d:2d}: max Q over 200 ascents = {best:.10f} (target 5); maximiser has {nz} nonzero entries (E_ab has 2), "
          f"max |Y_ab| = {np.abs(best_Y).max():.8f}; all ascent end-values >= 5-1e-9: {np.mean(np.array(vals) > 5 - 1e-9):.2f} fraction; "
          f"max over 20000 random Y = {samp:.4f}")

print("\n=== (iii) explicit gauge breaking by comp anchor and cell terms ===")
c = 1.1
for d in [3, 4, 6]:
    U = special_ortho_group.rvs(d, random_state=rng)
    Ub = special_ortho_group.rvs(d, random_state=rng)
    gi = special_ortho_group.rvs(d, random_state=rng)
    gj = special_ortho_group.rvs(d, random_state=rng)

    def Ean(U, Ub):
        S = U.T @ Ub
        return -0.5 * np.log(np.linalg.det(c * np.eye(d) + 0.5 * (S + S.T)))

    e0 = Ean(U, Ub)
    e_fixed = Ean(gi @ U @ gj.T, Ub)
    e_cov = Ean(gi @ U @ gj.T, gi @ Ub @ gj.T)
    e_glob_I = (Ean(gi @ U @ gi.T, np.eye(d)), Ean(U, np.eye(d)))
    phi = rng.standard_normal(d); e = np.eye(d)[0]
    print(f" d={d}: anchor E(U;Ub) = {e0:.6f}; after local gauge with Ub fixed = {e_fixed:.6f}; with Ub covariant = {e_cov:.6f}; "
          f"global diagonal g with Ub = I: {e_glob_I[0]:.6f} vs {e_glob_I[1]:.6f}; cell factor <phi,e> = {phi @ e:.4f} -> <g phi,e> = {(gi @ phi) @ e:.4f}")
