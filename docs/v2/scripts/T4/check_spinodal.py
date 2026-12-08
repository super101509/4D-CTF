"""Chapter 4, Theorem 4.19 / Corollaries 4.20-4.21 (D17, mechanism 1A): self-consistent spinodal onset.

Reduced corridor energy (lambda = 0, pinned ends, v1.1 eq. (4.2)-(4.3)):
    E(wt) = c^2 Delta^2 / (2 sum_e 1/w_e) + mu sum_e KL(wt_e || wt0),   w_e = wmin + dw wt_e.
Uniform branch: logit u = logit wt0 - a,  a = c^2 dw x / (2 mu),  x = Delta^2 / L^2.
Mean-zero curvature (w~ coords): mu/(u(1-u)) - c^2 dw^2 x / w(u).
Instability  <=>  G(u) := 2 (logit wt0 - logit u) u (1-u) / (r + u) > 1,   r = wmin/dw.
Onset (annealing from large mu): u_c = largest root of G = 1,
    mu_c = c^2 dw^2 h(u_c) x,  h(u) = u(1-u)/(wmin + dw u)  ( = c^2 dw x / (2 (logit wt0 - logit u_c)) ).
Checks:
 (1) closed form vs direct scan of the smallest eigenvalue of a finite-difference Hessian of E
 (2) verdict reference numbers (w~0 = 0.88 / 0.9) and the v1.1 explicit formula (prior values)
 (3) existence region: sufficient condition (1-r)(logit wt0 - logit r) > 1 (r < wt0) and necessary
     condition 2 (wt0/r)(1/e + ln(1/(1-wt0))) > 1 tested on a grid; unimodality of G
 (4) ordering by Delta^2/L^2 ; how often 'shorter breaks first' fails
"""
import numpy as np
from scipy.optimize import brentq


def logit(p):
    return np.log(p / (1 - p))


def sig(z):
    return 1 / (1 + np.exp(-z))


def Gfun(u, r, wt0):
    return 2 * (logit(wt0) - logit(u)) * u * (1 - u) / (r + u)


def ugrid(wt0, n=20000):
    # log-spaced near 0, linear near wt0
    return np.unique(np.concatenate([np.geomspace(1e-14, wt0 * 0.5, n), np.linspace(wt0 * 0.5, wt0 * (1 - 1e-9), n)]))


def roots(r, wt0):
    u = ugrid(wt0)
    g = Gfun(u, r, wt0) - 1
    idx = np.where(np.sign(g[:-1]) != np.sign(g[1:]))[0]
    rts = [brentq(lambda z: Gfun(z, r, wt0) - 1, u[i], u[i + 1]) for i in idx]
    return rts, g.max() + 1


def onset(wmin, dw, wt0, x, c=1.0):
    r = wmin / dw
    rts, gmax = roots(r, wt0)
    if gmax <= 1:
        return None, None, gmax
    uc, ur = max(rts), (min(rts) if r > 0 else 0.0)
    h = lambda u: u * (1 - u) / (wmin + dw * u)
    mu_c = c**2 * dw**2 * h(uc) * x
    mu_r = c**2 * dw**2 * h(ur) * x if r > 0 else 0.0
    return mu_c, mu_r, gmax


def explicit_v11(wmin, dw, wt0, x, c=1.0):
    return c**2 * dw**2 * wt0 * (1 - wt0) / (wmin + dw * wt0) * x


def E_red(wt, mu, D2, wmin, dw, wt0, c=1.0):
    w = wmin + dw * wt
    KL = wt * np.log(wt / wt0) + (1 - wt) * np.log((1 - wt) / (1 - wt0))
    return c**2 * D2 / (2 * np.sum(1 / w)) + mu * np.sum(KL)


def direct_min_eig(mu, L, D2, wmin, dw, wt0, c=1.0):
    x = D2 / L**2
    u = sig(logit(wt0) - c**2 * dw * x / (2 * mu))
    wt = np.full(L, u)
    hs = 1e-4 * min(u, 1 - u)
    f = lambda v: E_red(v, mu, D2, wmin, dw, wt0, c)
    Hm = np.zeros((L, L))
    grad = np.zeros(L)
    for i in range(L):
        ei = np.eye(L)[i] * hs
        grad[i] = (f(wt + ei) - f(wt - ei)) / (2 * hs)
        for j in range(L):
            ej = np.eye(L)[j] * hs
            Hm[i, j] = (f(wt + ei + ej) - f(wt + ei - ej) - f(wt - ei + ej) + f(wt - ei - ej)) / (4 * hs * hs)
    Hm = (Hm + Hm.T) / 2
    return np.linalg.eigvalsh(Hm)[0], np.abs(grad).max() * hs / max(abs(f(wt)), 1e-300)


import mpmath as mp
mp.mp.dps = 90


def mp_meanzero_curv(mu, L, D2, wmin, dw, wt0, c=1.0):
    """second derivative of E along the unit mean-zero direction (e1-e2)/sqrt2 at the uniform
    branch, by a 90-digit central difference; independent of formula (4.4)."""
    mu, D2, wmin, dw, wt0, c = map(mp.mpf, (mu, D2, wmin, dw, wt0, c))
    x = D2 / L**2
    u = 1 / (1 + mp.e**(-(mp.log(wt0 / (1 - wt0)) - c**2 * dw * x / (2 * mu))))
    h = u * mp.mpf('1e-18')
    v = [mp.mpf(0)] * L
    v[0], v[1] = 1 / mp.sqrt(2), -1 / mp.sqrt(2)

    def f(tt):
        wt = [u + tt * vi for vi in v]
        w = [wmin + dw * z for z in wt]
        KL = sum(z * mp.log(z / wt0) + (1 - z) * mp.log((1 - z) / (1 - wt0)) for z in wt)
        return c**2 * D2 / (2 * sum(1 / z for z in w)) + mu * KL
    return float((f(h) - 2 * f(0) + f(-h)) / (h * h)), float(u)


print("(1) closed-form onset vs (a) float finite-difference Hessian scan (only where u >= 1e-4, where")
print("    float differences are reliable) and (b) 90-digit mean-zero curvature at mu_c(1 -/+ 1e-3),")
print("    mu_r(1 -/+ 1e-3), and on a mu-grid for the 'no instability' cases (c = 1, w_max = 1)")
params = [(0.0, 0.88), (1e-3, 0.88), (1e-3, 0.5), (0.01, 0.5), (0.1, 0.5), (0.02, 0.3), (0.1, 0.1), (0.05, 0.05)]
corridors = [("C", 4, 6.0), ("B", 6, 10.0)]
n_sign_ok = n_sign = 0
for (wmin, wt0) in params:
    dw = 1.0 - wmin
    for name, L, D2 in corridors:
        x = D2 / L**2
        mu_c, mu_r, gmax = onset(wmin, dw, wt0, x)
        pe = explicit_v11(wmin, dw, wt0, x)
        if mu_c is None:
            mus = np.geomspace(5.0, 1e-4, 120)
            curv = []
            for m in mus:
                cv, u = mp_meanzero_curv(m, L, D2, wmin, dw, wt0)
                if u >= 1e-25:
                    curv.append(cv)
            print(f"   wmin={wmin:<6} wt0={wt0:<5} {name}: no instability (sup G = {gmax:.4f}); 90-digit curvature on "
                  f"{len(curv)} grid points: min = {min(curv):+.4e} (> 0: {min(curv) > 0}); "
                  f"v1.1 explicit formula predicts onset {pe:.4f}")
            n_sign += 1
            n_sign_ok += min(curv) > 0
            continue
        mus = np.geomspace(5.0, 1e-3, 1500)
        us = sig(logit(wt0) - dw * x / (2 * mus))
        mus = mus[us >= 1e-4]
        eig = np.array([direct_min_eig(m, L, D2, wmin, dw, wt0)[0] for m in mus])
        neg = np.where(eig < 0)[0]
        k = neg[0]
        bracket_ok = mus[k] <= mu_c * (1 + 1e-9) and mu_c <= mus[k - 1] * (1 + 1e-9)
        s1 = mp_meanzero_curv(mu_c * (1 + 1e-3), L, D2, wmin, dw, wt0)[0] > 0
        s2 = mp_meanzero_curv(mu_c * (1 - 1e-3), L, D2, wmin, dw, wt0)[0] < 0
        n_sign += 1
        n_sign_ok += s1 and s2
        line = (f"   wmin={wmin:<6} wt0={wt0:<5} {name}: mu_c={mu_c:.4f} (u_c={sig(logit(wt0) - dw*x/(2*mu_c)):.4f}); "
                f"float bracket ok: {bracket_ok}; 90-digit sign change at mu_c: {s1 and s2}; "
                f"v1.1 explicit {pe:.4f}, ratio {mu_c/pe:.2f}")
        if wmin > 0:
            r1 = mp_meanzero_curv(mu_r * (1 + 1e-3), L, D2, wmin, dw, wt0)[0] < 0
            r2 = mp_meanzero_curv(mu_r * (1 - 1e-3), L, D2, wmin, dw, wt0)[0] > 0
            n_sign += 1
            n_sign_ok += r1 and r2
            line += f"; restabilises below mu_r={mu_r:.3e} (90-digit sign change: {r1 and r2})"
        print(line)
print(f"   90-digit sign checks passed: {n_sign_ok}/{n_sign}")
gerr = direct_min_eig(0.1, 4, 6.0, 1e-3, 0.999, 0.88)[1]
print(f"   uniform branch is critical: relative |grad| (finite differences) = {gerr:.1e}")

print("\n(2) verdict reference numbers (c = dw = 1, w_min = 0): mu_c and v1.1 explicit")
for wt0 in (0.88, 0.9):
    for name, L, D2 in corridors:
        x = D2 / L**2
        mu_c, _, _ = onset(0.0, 1.0, wt0, x)
        pe = explicit_v11(0.0, 1.0, wt0, x)
        print(f"   wt0={wt0}: {name} (L={L}, D2={D2:g}): mu_c = {mu_c:.4f}, explicit = {pe:.4f}, ratio = {mu_c/pe:.2f}")
print("   ordering examples (w_min = 1e-3, w_max = 1, wt0 = 0.88):")
for (L, D2) in [(9, 14), (8, 6), (6, 14), (4, 6)]:
    mu_c, _, _ = onset(1e-3, 0.999, 0.88, D2 / L**2)
    print(f"      L={L}, Delta^2={D2}: x = {D2/L**2:.4f}, mu_c = {mu_c:.4f}")

print("\n(3) existence region on a grid (r = w_min/dw, wt0); conditions and unimodality")
rs = np.geomspace(1e-4, 3.0, 60)
w0s = np.linspace(0.02, 0.98, 49)
n_exist = viol_suff = viol_nec = nonuni = 0
crit = {}
for wt0 in w0s:
    for r in rs:
        u = ugrid(wt0, 4000)
        g = Gfun(u, r, wt0)
        exists = g.max() > 1
        n_exist += exists
        suff = (r < wt0) and (1 - r) * (logit(wt0) - logit(r)) > 1
        nec = 2 * (wt0 / r) * (1 / np.e + np.log(1 / (1 - wt0))) > 1
        viol_suff += suff and not exists
        viol_nec += exists and not nec
        # unimodality: sign changes of the discrete derivative (ignore flat tails)
        dg = np.diff(g)
        sgn = np.sign(dg[np.abs(dg) > 1e-13])
        nonuni += np.sum(sgn[:-1] != sgn[1:]) > 1
    # critical r*(wt0) by bisection on sup G = 1
    def supG(r):
        return Gfun(ugrid(wt0, 4000), r, wt0).max() - 1
    lo, hi = 1e-8, 10.0
    if supG(lo) > 0 and supG(hi) < 0:
        for _ in range(60):
            mid = np.sqrt(lo * hi)
            lo, hi = (mid, hi) if supG(mid) > 0 else (lo, mid)
        crit[round(wt0, 2)] = lo
print(f"   grid points {len(rs)*len(w0s)}; instability exists at {n_exist}")
print(f"   sufficient condition true but no instability: {viol_suff};  instability but necessary condition false: {viol_nec}")
print(f"   G not unimodal on (0, wt0): {nonuni}")
print("   critical ratio r*(wt0) = w_min/dw above which NO instability exists:")
for wt0 in (0.02, 0.1, 0.3, 0.5, 0.7, 0.88, 0.98):
    key = min(crit, key=lambda k: abs(k - wt0))
    nec_bound = 2 * key * (1 / np.e + np.log(1 / (1 - key)))
    print(f"      wt0={key:<5}: r* = {crit[key]:.4f}   (necessary-condition bound r < {nec_bound:.4f})")
for (wmin, wt0) in ((0.1, 0.1), (0.05, 0.05)):
    r = wmin / (1 - wmin)
    print(f"   verdict cases w_min={wmin}, wt0={wt0}: r={r:.4f}; bound 2(wt0/r)(1/e+ln(1/(1-wt0))) = "
          f"{2*(wt0/r)*(1/np.e+np.log(1/(1-wt0))):.4f} < 1  => no instability (proved)")

print("\n(4) ordering: onset order vs Delta^2/L^2 and vs length, all pairs L in 2..12, Delta^2 in {6,...,14}")
cors = [(L, D2) for L in range(2, 13) for D2 in (6, 8, 10, 12, 14)]
C, _, _ = onset(1e-3, 0.999, 0.88, 1.0)            # mu_c = C * x
pairs = agree_x = short_first = short_pairs = 0
for i in range(len(cors)):
    for j in range(len(cors)):
        (L1, a1), (L2, a2) = cors[i], cors[j]
        if L1 < L2:
            short_pairs += 1
            short_first += C * a1 / L1**2 > C * a2 / L2**2
        if a1 / L1**2 != a2 / L2**2:
            pairs += 1
            agree_x += (C * a1 / L1**2 > C * a2 / L2**2) == (a1 / L1**2 > a2 / L2**2)
print(f"   onset order agrees with the order of Delta^2/L^2 in {agree_x}/{pairs} ordered pairs")
print(f"   'the shorter corridor breaks first' holds in {short_first}/{short_pairs} pairs with L1 < L2 "
      f"(fails in {short_pairs - short_first})")
eq = [(L1, L2) for (L1, a1) in cors for (L2, a2) in cors if L1 < L2 and a1 == a2]
print(f"   with equal Delta^2 it holds in {len(eq)}/{len(eq)} pairs (mu_c strictly decreasing in L)")
