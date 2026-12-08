"""Referee checks for chapter 4, section 4.8 (mechanism 1A, review D17).

Notation: x = Delta^2/L^2, r = w_min/Delta_w, l0 = logit w0, phi(u) = l0 - logit u,
          G(u) = 2 phi(u) u(1-u)/(r+u),  h(u) = u(1-u)/(w_min + Delta_w u),  mu_c = c^2 Dw^2 h(u_c) x.
(1) unimodality of G (new proof): d ln G/du = (phi psi - 1)/(phi u(1-u)),
    psi(u) = 1 - 2u - u(1-u)/(r+u),  psi'(u) = -1 - r(1+r)/(r+u)^2  (sympy), hence G has at most one
    interior critical point; numerical root / sign-change census of G = 1 and G' on a grid.
(2) ratio mu_c / mu_v1.1 = h(u_c)/h(w0): not always > 1 when r > 0 (always > 1 when r = 0);
    direct Hessian check (finite differences of the reduced energy) at one counterexample.
(3) global minimisers of E(w) = c^2 Delta^2/(2 sum 1/w_e) + mu sum KL(w_e || w0) as mu -> 0:
    w_min = 0 -> single-edge collapse; w_min > 0 -> all gates closed; uniform critical point vs minimum.
Run: OMP_NUM_THREADS=1 python3 -I check_referee_spinodal.py
"""
import numpy as np
import sympy as sp
from scipy.optimize import brentq, minimize
from scipy.special import expit, xlogy

# ------------------------------------------------------------------------------------------ (1)
u, r, l0 = sp.symbols('u r l0', positive=True)
phi = l0 - sp.log(u / (1 - u))
psi = 1 - 2 * u - u * (1 - u) / (r + u)
Gs = 2 * phi * u * (1 - u) / (r + u)
lhs = sp.diff(sp.log(Gs), u)
rhs = (phi * psi - 1) / (phi * u * (1 - u))
print("(1) symbolic identities")
print("    d ln G/du - (phi psi - 1)/(phi u (1-u)) simplifies to:", sp.simplify(lhs - rhs))
print("    psi'(u) + 1 + r(1+r)/(r+u)^2 simplifies to:", sp.simplify(sp.diff(psi, u) + 1 + r * (1 + r) / (r + u) ** 2))


def logit(p):
    return np.log(p / (1 - p))


def G(uu, rr, w0):
    return 2 * (logit(w0) - logit(uu)) * uu * (1 - uu) / (rr + uu)


def hfun(uu, rr):            # h(u) * Delta_w
    return uu * (1 - uu) / (rr + uu)


census = dict(cases=0, unstable=0, roots_bad=0, crit_bad=0, F_bad=0)
ratios, ratios_r0 = [], []
worst = (np.inf, None)
for w0 in np.linspace(0.02, 0.98, 49):
    for rr in np.concatenate([[0.0], np.geomspace(1e-4, 3.0, 60)]):
        ug = np.unique(np.concatenate([np.geomspace(1e-13, w0 * 0.5, 3000),
                                       np.linspace(w0 * 0.5, w0 * (1 - 1e-10), 3000)]))
        Gv = G(ug, rr, w0)
        census['cases'] += 1
        # critical points of G: sign changes of the discrete derivative
        dG = np.diff(Gv)
        ncrit = int(np.sum(np.sign(dG[:-1]) * np.sign(dG[1:]) < 0))
        census['crit_bad'] += ncrit > 1
        Fv = (logit(w0) - logit(ug)) * (1 - 2 * ug - ug * (1 - ug) / (rr + ug)) - 1
        census['F_bad'] += int(np.sum(np.sign(Fv[:-1]) * np.sign(Fv[1:]) < 0)) > 1
        g1 = Gv - 1
        idx = np.where(np.sign(g1[:-1]) * np.sign(g1[1:]) < 0)[0]
        nroots = len(idx)
        if rr == 0.0:
            census['roots_bad'] += nroots != 1
        else:
            census['roots_bad'] += nroots not in (0, 2)
        if nroots == 0:
            continue
        census['unstable'] += 1
        uc = max(brentq(lambda z: G(z, rr, w0) - 1, ug[i], ug[i + 1], xtol=1e-15) for i in idx)
        ratio = hfun(uc, rr) / hfun(w0, rr)
        (ratios_r0 if rr == 0.0 else ratios).append(ratio)
        if ratio < worst[0]:
            worst = (ratio, (w0, rr, uc))
print(f"    grid (w0, r): {census['cases']} cases, {census['unstable']} with an unstable window; "
      f"cases with >1 critical point of G: {census['crit_bad']}; with >1 sign change of phi*psi-1: {census['F_bad']}; "
      f"root-count anomalies (r=0: must be 1; r>0: 0 or 2): {census['roots_bad']}")

# ------------------------------------------------------------------------------------------ (2)
ratios = np.array(ratios)
print("\n(2) ratio mu_c / mu_v1.1 = h(u_c)/h(w0)")
print(f"    r = 0: min ratio {min(ratios_r0):.4f} over {len(ratios_r0)} cases (always > 1)")
print(f"    r > 0: {np.sum(ratios < 1)}/{len(ratios)} cases with ratio < 1; min ratio {worst[0]:.4f} at "
      f"w0 = {worst[1][0]:.2f}, r = {worst[1][1]:.5f}, u_c = {worst[1][2]:.5f}")

# direct Hessian check at a counterexample: corridor C (L = 4, Delta^2 = 6), c = 1, w_max = 1
w0, rr = worst[1][0], worst[1][1]
w_min = rr / (1 + rr)
Dw = 1 - w_min
L, D2, c = 4, 6.0, 1.0
x = D2 / L ** 2
ug = np.geomspace(1e-12, w0 * (1 - 1e-12), 200000)
g1 = G(ug, rr, w0) - 1
idx = np.where(np.sign(g1[:-1]) * np.sign(g1[1:]) < 0)[0]
roots = [brentq(lambda z: G(z, rr, w0) - 1, ug[i], ug[i + 1], xtol=1e-15) for i in idx]
uc, ur = max(roots), min(roots)
mu_c = c ** 2 * Dw ** 2 * hfun(uc, rr) / Dw * x
mu_r = c ** 2 * Dw ** 2 * hfun(ur, rr) / Dw * x
mu_v11 = c ** 2 * Dw ** 2 * hfun(w0, rr) / Dw * x


def energy(wt, mu):
    we = w_min + Dw * wt
    kl = wt * np.log(wt / w0) + (1 - wt) * np.log((1 - wt) / (1 - w0))
    return c ** 2 * D2 / (2 * np.sum(1 / we)) + mu * np.sum(kl)


def uniform_point(mu):
    lg = logit(w0) - c ** 2 * Dw * x / (2 * mu)
    return 1 / (1 + np.exp(-lg))


def min_meanzero_curv(mu, h=1e-5):
    uu = uniform_point(mu)
    w = np.full(L, uu)
    H = np.zeros((L, L))
    for i in range(L):
        for j in range(L):
            ei = np.zeros(L); ei[i] = h
            ej = np.zeros(L); ej[j] = h
            H[i, j] = (energy(w + ei + ej, mu) - energy(w + ei - ej, mu) - energy(w - ei + ej, mu)
                       + energy(w - ei - ej, mu)) / (4 * h * h)
    P = np.eye(L) - np.ones((L, L)) / L
    ev = np.linalg.eigvalsh(P @ H @ P)
    return np.sort(ev)[1]          # smallest eigenvalue on the mean-zero subspace (one zero from P)


print(f"    counterexample (w0 = {w0}, r = {rr}, i.e. w_min = {w_min:.5f}, w_max = 1), corridor C:")
print(f"      exact window (mu_r, mu_c) = ({mu_r:.5f}, {mu_c:.5f}); v1.1 explicit threshold mu_v1.1 = {mu_v11:.5f}")
for mu in (0.5 * (mu_c + mu_v11), 0.999 * mu_c, 1.001 * mu_c):
    print(f"      mu = {mu:.5f}: smallest mean-zero Hessian eigenvalue (finite differences) = "
          f"{min_meanzero_curv(mu):+.4e}")

# ------------------------------------------------------------------------------------------ (3)
print("\n(3) global minimisers of the reduced energy (corridor C: L = 4, Delta^2 = 6, c = 1, w_max = 1, w0 = 0.88)")
w0 = 0.88
rng = np.random.default_rng(0)
for w_min in (0.0, 1e-3, 0.1):
    Dw = 1 - w_min
    rr = w_min / Dw

    def E(wt, mu):
        we = w_min + Dw * wt
        kl = xlogy(wt, wt / w0) + xlogy(1 - wt, (1 - wt) / (1 - w0))
        with np.errstate(divide='ignore'):
            inv = np.sum(1 / we)
        return c ** 2 * D2 / (2 * inv) + mu * np.sum(kl)

    print(f"  w_min = {w_min}:")
    for mu in (0.2, 0.05, 0.01, 1e-3, 1e-4, 1e-5):
        best = (np.inf, None)
        starts = [np.full(L, expit(logit(w0) - c ** 2 * Dw * x / (2 * mu)))]
        for k in range(L):
            s0 = np.full(L, w0); s0[k] = 1e-6
            starts.append(s0)
        starts.append(np.full(L, 1e-6))
        for _ in range(12):
            starts.append(rng.uniform(1e-4, 1 - 1e-4, L))
        for s0 in starts:
            s0 = np.clip(s0, 1e-12, 1 - 1e-9)
            res = minimize(lambda z: E(z, mu), s0, method='L-BFGS-B', bounds=[(1e-14, 1 - 1e-12)] * L,
                           options=dict(ftol=1e-15, gtol=1e-12, maxiter=5000))
            if res.fun < best[0]:
                best = (res.fun, res.x)
        wt = np.sort(best[1])
        uu = expit(logit(w0) - c ** 2 * Dw * x / (2 * mu))
        Eu = E(np.full(L, max(uu, 1e-300)), mu)
        we = w_min + Dw * best[1]
        cond = 1 / np.sum(1 / we)
        closed = int(np.sum(wt < 1e-3))
        print(f"    mu={mu:<7g}: sorted minimiser w~ = [{', '.join(f'{v:.2e}' for v in wt)}]; gates < 1e-3: {closed}; "
              f"conductance 1/S = {cond:.3e} (minimum w_min/L = {w_min / L:.3e}); "
              f"E(uniform) - E(min) = {Eu - best[0]:.3e}")
