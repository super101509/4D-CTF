"""Chapter 4, Proposition 4.12 / Corollary 4.13: resonance spectra M(g,h) = tr(g^T h)/d over
distinct pointers, for the pointer groups of v2.0 sec.5 and for the full B_d^+.

(1) rho(S5) in B6+ (v1.1 / v2.0 d_m = 6)            brute force over all ordered pairs
(2) rho(S5) in B8+ via blockdiag(P, I2, sgn)          brute force (= 3*1+ + 1- + 4+ embedding)
(3) rho(S7) in B8+ via blockdiag(P, sgn)              brute force over all 5040^2 pairs
(4) rho(S15) in B16+                                   character formula fix+sgn over cycle types
(5) full B_d^+ (d = 6, 8 brute force over all signed permutations; d = 16 formula)
(6) thresholds tau = 0.75, 0.875: separation and robustness radius
    delta*(tau) = min( sqrt(2d(1-tau)), D_min - sqrt(2d(1-tau)) ),  D_min^2 = min ||g-h||_F^2
(7) Monte-Carlo check of the robustness radius with orthogonal perturbations.
(8) refined orthogonal radius delta_ref (uses Q~ in SO(d)) and an adversarial SLSQP check of it.
"""
import os
import sys
import itertools
from fractions import Fraction
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t4_lib import Rep, rho, sign, cyc

np.set_printoptions(precision=6, suppress=True)


def spectrum_pairs(mats, d, chunk=400):
    """set of M values over ordered pairs g != h, and min squared Frobenius distance"""
    N = len(mats)
    flat = mats.reshape(N, -1)
    vals = set()
    for a in range(0, N, chunk):
        blk = flat[a:a + chunk] @ flat.T          # tr(g_i^T g_j)
        for r in range(blk.shape[0]):
            row = np.rint(blk[r]).astype(int)
            row = np.delete(row, a + r)           # remove the diagonal (g = h)
            vals.update(np.unique(row).tolist())
    vals = sorted(vals)
    Mvals = [Fraction(v, d) for v in vals]
    dmin2 = 2 * d - 2 * max(vals)                 # ||g-h||^2 = 2d - 2 tr(g^T h)
    return Mvals, dmin2


def fmt(fr):
    return "{" + ", ".join(str(x) for x in fr) + "}"


print("(1)-(3) pointer subgroups, brute force over all ordered pairs of distinct elements")
cases = [("rho(S5) in B6+  [d_m=6]", 5, 6), ("rho(S5) in B8+ = 3*1+ + 1- + 4+  [d_m=8]", 5, 8),
         ("rho(S7) in B8+  [d_m=8]", 7, 8)]
results = {}
for name, n, d in cases:
    mats = np.array([rho(p, d) for p in itertools.permutations(range(n))])
    Mv, dmin2 = spectrum_pairs(mats, d)
    results[name] = (Mv, dmin2, d)
    print(f"  {name}: |G|={len(mats)}; M spectrum (distinct) = {fmt(Mv)}")
    print(f"      max M = {max(Mv)} = {float(max(Mv)):.4f};  min ||g-h||_F^2 = {dmin2}")

print("\n    character check (M(g,h) = chi(g^{-1}h)/d, chi = fix + sgn): ", end="")
ok = True
for n, d in ((5, 6), (7, 8)):
    for p in itertools.permutations(range(n)):
        fix = sum(1 for i in range(n) if p[i] == i) + (d - 1 - n)
        if int(round(np.trace(rho(p, d)))) != fix + sign(p):
            ok = False
print("holds for all elements of S5 (d=6) and S7 (d=8):", ok)


def partitions(n, maxpart=None):
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield ()
        return
    for k in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


print("\n(4) rho(S15) in B16+ via chi = fix + sgn over all cycle types of S15")
d = 16
chis = set()
argmax = None
for lam in partitions(15):
    if lam == (1,) * 15:
        continue
    fix = sum(1 for x in lam if x == 1)
    sg = (-1) ** sum(x - 1 for x in lam)
    c = fix + sg
    if argmax is None or c > argmax[0]:
        argmax = (c, lam)
    chis.add(c)
Mv16 = sorted(Fraction(c, d) for c in chis)
print(f"  M spectrum (distinct) = {fmt(Mv16)}")
print(f"  max M = {max(Mv16)} = {float(max(Mv16)):.4f} attained by cycle type {argmax[1][:3]}...; min ||g-h||^2 = {2*d - 2*max(chis)}")
results["rho(S15) in B16+  [d_m=16]"] = (Mv16, 2 * d - 2 * max(chis), d)

print("\n(5) full B_d^+ (all signed permutation matrices with det +1)")
for d in (6, 8):
    perms = np.array(list(itertools.permutations(range(d))), dtype=np.int8)
    fixmask = (perms == np.arange(d)).astype(np.int16)                  # (d!, d)
    psign = np.array([sign(tuple(p)) for p in perms], dtype=np.int16)
    signs = np.array(list(itertools.product((1, -1), repeat=d)), dtype=np.int16)   # (2^d, d)
    tr = fixmask @ signs.T                                               # trace of D*P
    det = np.outer(psign, signs.prod(axis=1))
    trp = tr[det == 1]
    n_el = trp.size
    n_id = int(np.sum(trp == d))
    vals = sorted(set(trp.tolist()))
    vals_ne = sorted(set(trp[trp != d].tolist())) if n_id == 1 else None
    print(f"  B{d}+: |B{d}+| = {n_el} (= 2^{d-1} {d}! = {2**(d-1)*int(np.prod(range(1, d+1)))}); "
          f"identity count {n_id}; max M over g != I = {Fraction(max(vals_ne), d)} = {max(vals_ne)/d:.4f}; "
          f"min ||g-h||^2 = {2*d - 2*max(vals_ne)}")
    results[f"full B{d}+"] = (sorted(Fraction(v, d) for v in vals_ne), 2 * d - 2 * max(vals_ne), d)
results["full B16+"] = ([Fraction(14, 16)], 4, 16)
print("  B16+: max M over g != I = (d-2)/d = 7/8 = 0.875 (90-degree coordinate rotation; proof in text)")

print("\n(6) thresholds: exact separation needs max_{g!=h} M < tau < 1.  Two robustness radii:")
print("    orthogonal Q~ (chord ||Q~-g||_F <= delta):  delta_o(tau) = min(r, D_min - r), r = sqrt(2d(1-tau))  [sufficient]")
print("    arbitrary  Q~ (||Q~-g||_F <= delta):        delta_a(tau) = sqrt(d) min(1-tau, tau-M_max)    [tight]")
print(f"  {'group':<44}{'max M':>8}{'tau=0.75 (d_o, d_a)':>22}{'tau=0.875 (d_o, d_a)':>23}{'tau_mid':>9}{'tau_o':>8}")
for name, (Mv, dmin2, d) in results.items():
    mx = float(max(Mv))
    row = f"  {name:<44}{mx:>8.4f}"
    for tau in (0.75, 0.875):
        if mx < tau:
            r = np.sqrt(2 * d * (1 - tau))
            d_o = min(r, np.sqrt(dmin2) - r)
            d_a = np.sqrt(d) * min(1 - tau, tau - mx)
            row += f"{'(' + format(d_o, '.3f') + ', ' + format(d_a, '.3f') + ')':>22}"
        else:
            row += f"{'FAILS':>22}"
    row += f"{(mx + 1) / 2:>9.4f}{1 - dmin2 / (8 * d):>8.4f}"
    print(row)
print("  (tau_mid = midpoint of the M-gap, maximises d_a;  tau_o = 1 - D_min^2/(8d), maximises d_o = D_min/2)")

print("\n(7) Monte Carlo: (a) orthogonal Q~ = g exp(X), ||X||_F = delta (random + geodesic-to-nearest direction);")
print("    (b) additive worst case Q~ = g + E, ||E||_F = delta, E = +delta h/sqrt(d) (h nearest other element)")
print("        if tau - M_max <= 1 - tau, else E = -delta g/sqrt(d).  Misclassification of 'M(h,Q~)>tau <=> h=g'.")
from scipy.linalg import logm, expm
rng = np.random.default_rng(3)
for (n, d, tau) in ((5, 6, 0.75), (5, 6, 0.875), (5, 8, 0.875), (7, 8, 0.875)):
    G = np.array([rho(p, d) for p in itertools.permutations(range(n))])
    flat = G.reshape(len(G), -1)
    key = [k for k in results if f"S{n}" in k and f"B{d}+" in k][0]
    Mv, dmin2, _ = results[key]
    mx = float(max(Mv))
    r = np.sqrt(2 * d * (1 - tau))
    d_o = min(r, np.sqrt(dmin2) - r)
    d_a = np.sqrt(d) * min(1 - tau, tau - mx)
    lines = []
    for label, dstar in (("(a) orthogonal", d_o), ("(b) additive  ", d_a)):
        outs = []
        for frac in (0.99, 1.01, 1.25):
            delta = frac * dstar
            bad, trials = 0, 200
            for _ in range(trials):
                i = int(rng.integers(len(G)))
                Ms = flat @ G[i].ravel() / d
                Ms[i] = -9
                nearest = np.where(np.isclose(Ms, Ms.max()))[0]
                j = int(nearest[rng.integers(len(nearest))])
                if label.startswith("(a)"):
                    A = rng.standard_normal((d, d)); A = A - A.T
                    Lg = np.real(logm(G[i].T @ G[j])); Lg = (Lg - Lg.T) / 2
                    X = 0.3 * A / np.linalg.norm(A) + Lg / np.linalg.norm(Lg)
                    Q = G[i] @ expm(delta * X / np.linalg.norm(X))
                else:
                    if tau - mx <= 1 - tau:
                        Q = G[i] + delta * G[j] / np.sqrt(d)
                    else:
                        Q = G[i] - delta * G[i] / np.sqrt(d)
                pred = np.where(flat @ Q.ravel() / d > tau)[0]
                bad += not (len(pred) == 1 and pred[0] == i)
            outs.append(f"{frac:.2f}x: {bad}/{trials}")
        lines.append(f"      {label} radius {dstar:.3f}:  " + ";  ".join(outs))
    print(f"  S{n} in B{d}+, tau={tau}")
    print("\n".join(lines))

print("\n(8) refined orthogonal radius for the pointer groups rho(S_n) (n = d-1, or S5 in B8+), Q~ in SO(d):")
print("    Q~ = g(I+E), E+E^T = -E^T E, ||E||_F = delta, c = g^T h  =>")
print("    M(h,Q~) <= M(g,h) + (||skew c||_F delta + mu_-(c) delta^2 / 2) / d,  mu_- = max(0, -lambda_min(sym c)).")
print("    3-cycles: ||skew c|| = sqrt(3/2), mu_- = 1/2; all other h != g have ||h-g||_F^2 >= 8 (triangle bound).")
print("    delta_ref(tau) = min( r, delta_3, sqrt(8) - r ),  delta_3 = 2(-sqrt(3/2) + sqrt(3/2 + tau d - (d-3))).")
print("    Adversarial check: maximise <c, expm(X)> over X in so(d) subject to ||expm(X)-I||_F <= delta")
print("    (SLSQP, analytic gradients via expm_frechet, 6 random starts + the single-plane candidate),")
print("    for c = 3-cycle (012), transposition (01) and double transposition (01)(23).")
from scipy.linalg import expm_frechet
from scipy.optimize import minimize


def adv_max(c, d, delta, rng, starts=6):
    iu = np.triu_indices(d, 1)

    def X_of(x):
        X = np.zeros((d, d)); X[iu] = x; return X - X.T

    def f(x):
        X = X_of(x)
        Q, Lc = expm_frechet(X.T, c)
        val = np.sum(c * expm(X))
        Gm = Lc
        return -val, -(Gm[iu] - Gm.T[iu])

    def g(x):
        return np.trace(expm(X_of(x))) - (d - delta**2 / 2)

    def gj(x):
        Q = expm(X_of(x)).T
        return Q[iu] - Q.T[iu]

    best = -np.inf
    # single-plane candidate: rotate the support of c towards c (log of c restricted, scaled)
    Lc = np.real(logm(c)); Lc = (Lc - Lc.T) / 2
    cands = []
    if np.linalg.norm(Lc) > 1e-12:
        cands.append(Lc[iu] / np.linalg.norm(Lc) * 0.3)
    for _ in range(starts):
        A = rng.standard_normal((d, d)); A = A - A.T
        cands.append((A / np.linalg.norm(A) * 0.3)[iu])
    for x0 in cands:
        res = minimize(f, x0, jac=True, method='SLSQP',
                       constraints=[dict(type='ineq', fun=g, jac=gj)], options=dict(maxiter=300, ftol=1e-12))
        if g(res.x) >= -1e-9:
            best = max(best, -res.fun)
    return best


def perm_mat(p, d):
    return rho(p, d)


rng8 = np.random.default_rng(8)
cases = [(5, 6, 0.75), (5, 6, 0.875), (7, 8, 0.875), (5, 8, 0.875), (15, 16, 0.875)]
for (n, d, tau) in cases:
    r = np.sqrt(2 * d * (1 - tau))
    d3 = 2 * (-np.sqrt(1.5) + np.sqrt(1.5 + tau * d - (d - 3)))
    dref = min(r, d3, np.sqrt(8) - r)
    mx = (d - 3) / d
    d_o = min(r, np.sqrt(6) - r)
    c3 = perm_mat(cyc(n, (0, 1, 2)), d)
    c2 = perm_mat(cyc(n, (0, 1)), d)
    c22 = perm_mat(cyc(n, (0, 1), (2, 3)), d)
    print(f"  S{n} in B{d}+, tau={tau}: r={r:.4f}, delta_3={d3:.4f}, sqrt8-r={np.sqrt(8)-r:.4f} -> delta_ref={dref:.4f}"
          f" (plain triangle radius d_o={d_o:.4f})")
    deltas = [0.5, 0.99 * dref, 1.01 * dref] if d == 16 else [0.99 * dref, 1.01 * dref]
    for delta in deltas:
        out = []
        worst = -np.inf
        for name, c in (("3-cyc", c3), ("transp", c2), ("2x2", c22)):
            m = adv_max(c, d, delta, rng8) / d
            sk = np.linalg.norm((c - c.T) / 2)
            mu = max(0.0, -np.linalg.eigvalsh((c + c.T) / 2).min())
            bound = (np.trace(c) + sk * delta + mu * delta**2 / 2) / d
            out.append(f"{name}: max M={m:.4f} (bound {bound:.4f})")
            worst = max(worst, m)
        idm = 1 - delta**2 / (2 * d)
        ok = worst < tau < idm
        print(f"      delta={delta:.4f}: " + "; ".join(out) + f"; M(g,Q~)={idm:.4f}; test exact: {ok}; "
              f"margin min(tau - max M, M(g,Q~) - tau) = {min(tau - worst, idm - tau):+.4f}")
