"""Referee check for chapter 4, Corollary 4.14 (thresholds and robustness radii, IF3).

(1) Reparametrise tau = 1 - y/d.  For the pointer group rho(S_{d-1}) in B_d^+ (max_{g!=h} M = (d-3)/d):
       additive radius   d_a(tau)   = sqrt(d) min(1-tau, tau-(d-3)/d) = min(y, 3-y)/sqrt(d)
       refined orthogonal radius delta_ref(tau) = min( sqrt(2y), 2(sqrt(4.5-y)-sqrt(1.5)), sqrt(8)-sqrt(2y) )
    so delta_ref depends on (d, tau) only through y = d(1-tau).  Table for d = 6, 8, 16 at the v2.0 / draft
    thresholds, at the gap midpoint tau = 1 - 3/(2d) (y = 1.5) and at the delta_ref-optimal y*.
(2) Adversarial confirmation (SLSQP over so(d), analytic gradients) that at 0.99 delta_ref the decision
    'M(h,Q~) > tau <=> h = g' is exact for Q~ in SO(d), for the new thresholds.
Run: OMP_NUM_THREADS=1 python3 -I check_referee_radius.py
"""
import numpy as np
from scipy.linalg import expm, expm_frechet
from scipy.optimize import minimize, brentq, minimize_scalar


def d_a(d, tau):
    return np.sqrt(d) * min(1 - tau, tau - (d - 3) / d)


def delta_ref_y(y):
    return min(np.sqrt(2 * y), 2 * (np.sqrt(4.5 - y) - np.sqrt(1.5)), np.sqrt(8) - np.sqrt(2 * y))


def delta_ref(d, tau):
    return delta_ref_y(d * (1 - tau))


# y* : sqrt(2y) = 2(sqrt(4.5-y) - sqrt(1.5))
ystar = brentq(lambda y: np.sqrt(2 * y) - 2 * (np.sqrt(4.5 - y) - np.sqrt(1.5)), 0.1, 2.9)
res = minimize_scalar(lambda y: -delta_ref_y(y), bounds=(1e-6, 3 - 1e-6), method='bounded',
                      options=dict(xatol=1e-12))
print("(1) delta_ref as a function of y = d(1-tau) only")
print(f"    y* (sqrt(2y) = delta_3) = {ystar:.6f}, delta_ref(y*) = {delta_ref_y(ystar):.6f}; "
      f"bounded maximiser y = {res.x:.6f}, max = {-res.fun:.6f}; sqrt(8)-sqrt(2y*) = {np.sqrt(8)-np.sqrt(2*ystar):.4f}")
print(f"    midpoint y = 1.5: delta_ref = {delta_ref_y(1.5):.6f} (= 2(sqrt3 - sqrt1.5) = {2*(np.sqrt(3)-np.sqrt(1.5)):.6f})")
rows = []
for d, taus in ((6, [0.75]), (8, [0.875]), (16, [0.875])):
    mid = 1 - 1.5 / d
    best = 1 - ystar / d
    for tau, tag in [(x, 'v2.0' if d != 16 else 'draft') for x in taus] + [(mid, 'midpoint'), (1 - 1.0 / d, 'y=1'),
                                                                       (best, 'delta_ref-opt')]:
        rows.append((d, tag, tau, d * (1 - tau), d_a(d, tau), delta_ref(d, tau)))
print("    d   choice          tau       y      d_a     delta_ref   (exact decision for ||Q~-g||_F < radius)")
for (d, tag, tau, y, da, dr) in rows:
    print(f"    {d:<3} {tag:<14} {tau:.5f}  {y:.4f}  {da:.4f}  {dr:.4f}")

# ------------------------------------------------------------------------------------------------
print("\n(2) adversarial check: max over X in so(d), ||expm(X)-I||_F <= delta, of M(h, g expm(X)) for")
print("    h^{-1}g... i.e. c = g^T h a 3-cycle / transposition; identity side M(g,Q~) = 1 - delta^2/(2d)")


def perm_block(d, cyc):
    P = np.eye(d)
    n = len(cyc)
    Q = np.eye(d)
    for i in range(n):
        Q[:, cyc[i]] = 0
    for i in range(n):
        Q[cyc[(i + 1) % n], cyc[i]] = 1.0
    return Q


def adv(c, d, delta, rng, starts=4):
    iu = np.triu_indices(d, 1)

    def X_of(x):
        X = np.zeros((d, d))
        X[iu] = x
        return X - X.T

    def f(x):
        X = X_of(x)
        E, L = expm_frechet(X, np.eye(d))          # value only via E
        val = np.sum(c * E)
        # gradient of <c, expm(X)> w.r.t. X is the Frechet adjoint: expm_frechet(X^T, c)
        _, Gm = expm_frechet(X.T, c)
        return -val, -(Gm[iu] - Gm.T[iu])

    def g(x):
        return np.trace(expm(X_of(x))) - (d - delta ** 2 / 2)

    def gj(x):
        Q = expm(X_of(x)).T
        return Q[iu] - Q.T[iu]

    best = -np.inf
    cands = []
    for _ in range(starts):
        A = rng.standard_normal((d, d))
        A = A - A.T
        cands.append((A / np.linalg.norm(A) * 0.3)[iu])
    # directed start: towards c along its principal log (3-cycle block rotation)
    w, V = np.linalg.eig(c)
    Lc = np.real(V @ np.diag(np.log(w.astype(complex))) @ np.linalg.inv(V))
    Lc = (Lc - Lc.T) / 2
    if np.linalg.norm(Lc) > 1e-12:
        cands.append((Lc / np.linalg.norm(Lc) * 0.3)[iu])
    for x0 in cands:
        r = minimize(f, x0, jac=True, method='SLSQP', constraints=[dict(type='ineq', fun=g, jac=gj)],
                     options=dict(maxiter=300, ftol=1e-12))
        if g(r.x) >= -1e-9:
            best = max(best, -r.fun)
    return best / d


rng = np.random.default_rng(1)
for d, tau, tag in ((16, 1 - 1.5 / 16, 'midpoint 29/32'), (16, 1 - ystar / 16, 'delta_ref-opt'),
                    (8, 1 - 1.5 / 8, 'midpoint 13/16'), (6, 1 - ystar / 6, 'delta_ref-opt')):
    dr = delta_ref(d, tau)
    delta = 0.99 * dr
    c3 = perm_block(d, [0, 1, 2])
    c2 = perm_block(d, [0, 1])
    c2[d - 1, d - 1] = -1.0                      # odd permutation: parity slot -1 (rho(S_{d-1}))
    m3 = adv(c3, d, delta, rng)
    m2 = adv(c2, d, delta, rng)
    idm = 1 - delta ** 2 / (2 * d)
    bound3 = ((d - 3) + np.sqrt(1.5) * delta + delta ** 2 / 4) / d
    print(f"  d={d:<2} tau={tau:.5f} ({tag}): delta = 0.99 delta_ref = {delta:.4f}; max M over 3-cycle neighbours "
          f"{m3:.4f} (bound {bound3:.4f}), over transposition neighbours {m2:.4f}; M(g,Q~) = {idm:.4f}; "
          f"margin = {min(tau - max(m3, m2), idm - tau):+.4f}")
