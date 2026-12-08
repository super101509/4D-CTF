"""T6 referee checks for section 6.5 (anti-blur, A07/F28).

 1. Adversarial test of the concentration bound (Prop. 6.18(ii)), isotropic A = alpha I, alpha < lam:
       P_T(|phi| <= r_b) <= r_b^d/(d r*^(d-1)) e^(1/2) max{1/r*, r* sqrt(9 lam/(2T))} exp(-lam (r*^2-r_b^2)^2/(4T))
    over d in 1..32, lam in [1e-2, 1e2], alpha in [-5 lam, 0.99 lam], T in [1e-4, 1e2], r_b in (0, r*),
    exact probabilities in log space; random search + Nelder-Mead on log(bound/exact).
 2. Barrier with anisotropic A: min_phi V = a/2 - a^2/(4 lam) for a = lambda_min(A) < lam (multi-start BFGS).
 3. Basin weights of the 'trained' angular energy with TRUE gradient-flow basins (arcs between consecutive
    local maxima) versus the nearest-centre sectors used in t6_antiblur.py.
Run: OMP_NUM_THREADS=1 python3 -I t6_ref_antiblur_extra.py   (prints only, writes nothing)
"""
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp

rng = np.random.default_rng(99)


def log_int(logf, a, b, n=40001):
    """log of int_a^b exp(logf(r)) dr (trapezoid in log space)"""
    r = np.linspace(a, b, n)
    lf = logf(r)
    wts = np.full(n, (b - a) / (n - 1)); wts[0] *= 0.5; wts[-1] *= 0.5
    return logsumexp(lf + np.log(wts))


def log_ratio(d, lam, alpha, T, rb_frac):
    """log(bound) - log(exact P_T(|phi| <= r_b)); r_b = rb_frac * r*"""
    rs2 = 1.0 - alpha / lam
    rs = np.sqrt(rs2)
    rb = rb_frac * rs

    def logf(r):
        with np.errstate(divide="ignore"):
            return (d - 1) * np.log(np.maximum(r, 1e-300)) - lam * (r * r - rs2) ** 2 / (4 * T)
    # outer cut-off where lam (r^2 - r*^2)^2/(4T) = 400 + (d-1) log r margin
    rmax = np.sqrt(rs2 + np.sqrt(4 * T * (800.0 + 4 * d) / lam)) + 1.0
    lnum = log_int(logf, 0.0, rb, 20001)
    # split the denominator at r_b and around r* for resolution
    w = np.sqrt(np.sqrt(T / lam))
    knots = sorted(set([0.0, rb, max(rb, rs - 6 * w), rs, min(rmax, rs + 6 * w), rmax]))
    lden = logsumexp([log_int(logf, knots[i], knots[i + 1], 20001) for i in range(len(knots) - 1) if knots[i + 1] > knots[i]])
    lexact = lnum - lden
    lbound = (d * np.log(rb) - np.log(d) - (d - 1) * np.log(rs) + 0.5
              + np.log(max(1.0 / rs, rs * np.sqrt(9 * lam / (2 * T)))) - lam * (rs2 - rb * rb) ** 2 / (4 * T))
    return lbound - lexact, lexact, lbound


print("=== 1. adversarial test of the concentration bound (margin = log(bound/exact) must be >= 0)")
worst = (np.inf, None)
for t in range(1500):
    d = int(rng.integers(1, 33))
    lam = 10 ** rng.uniform(-2, 2)
    alpha = lam * rng.uniform(-5, 0.99)
    T = 10 ** rng.uniform(-4, 2)
    rbf = rng.uniform(0.01, 0.999)
    m, le, lb = log_ratio(d, lam, alpha, T, rbf)
    if m < worst[0]:
        worst = (m, (d, lam, alpha, T, rbf, le, lb))
print("  1500 random cases: min log(bound/exact) = %.4f at (d, lam, alpha, T, r_b/r*) = (%d, %.3g, %.3g, %.3g, %.3f), "
      "log P = %.3f, log bound = %.3f" % ((worst[0],) + worst[1]))


def obj(x, d):
    lam = 10 ** np.clip(x[0], -2, 2)
    alpha = lam * np.clip(x[1], -5, 0.99)
    T = 10 ** np.clip(x[2], -4, 2)
    rbf = np.clip(x[3], 0.01, 0.999)
    return log_ratio(d, lam, alpha, T, rbf)[0]


for d in (1, 2, 3, 8, 32):
    best = np.inf
    for rs_ in range(6):
        x0 = np.array([rng.uniform(-2, 2), rng.uniform(-5, 0.99), rng.uniform(-4, 2), rng.uniform(0.01, 0.999)])
        res = minimize(obj, x0, args=(d,), method="Nelder-Mead", options={"maxiter": 600, "xatol": 1e-4, "fatol": 1e-6})
        best = min(best, res.fun)
    print("  d=%2d: Nelder-Mead (6 restarts) min log(bound/exact) = %.4f  -> bound/exact >= %.3f" % (d, best, np.exp(best)))
# low-temperature looseness of the numerator estimate: ratio grows like 1/T
for T in (1e-1, 1e-2, 1e-3):
    m, le, lb = log_ratio(2, 4.0, 0.0, T, 0.5)
    print("  d=2, lam=4, alpha=0, r_b=1/2: T=%.0e  exact %.3e  bound %.3e  ratio %.2f" % (T, np.exp(le), np.exp(lb), np.exp(m)))

print("\n=== 2. anisotropic A: min V = a/2 - a^2/(4 lam), a = lambda_min(A) < lam ; barrier V(0) - min V = (lam - a)^2/(4 lam)")
errs = []
for t in range(200):
    d = int(rng.integers(1, 7))
    lam = 10 ** rng.uniform(-1, 1)
    B = rng.standard_normal((d, d)); A = (B + B.T) / 2 * rng.uniform(0.1, 3)
    a = np.linalg.eigvalsh(A)[0]
    if a >= lam:
        continue
    V = lambda x: lam / 4 * (x @ x - 1) ** 2 + 0.5 * x @ A @ x
    gV = lambda x: lam * (x @ x - 1) * x + A @ x
    best = min(minimize(V, rng.standard_normal(d) * 2, jac=gV, method="BFGS", options={"gtol": 1e-12}).fun for _ in range(8))
    errs.append(abs(best - (a / 2 - a * a / (4 * lam))))
print("  %d random (d, lam, A): max |numerical min - formula| = %.1e" % (len(errs), max(errs)))

print("\n=== 3. trained angular energy: true gradient-flow basins vs nearest-centre sectors")
th = np.linspace(-np.pi, np.pi, 400001)[:-1]
centers = np.array([0.0, np.pi / 2, np.pi, -np.pi / 2])
pdata = np.array([0.4, 0.3, 0.2, 0.1])
kap0, T0 = 8.0, 0.2
mix = sum(p * np.exp(kap0 * np.cos(th - c)) for p, c in zip(pdata, centers))
g = -T0 * np.log(mix)
n = th.size
gl, gr = np.roll(g, 1), np.roll(g, -1)
imax = np.where((g > gl) & (g >= gr))[0]
imin = np.where((g < gl) & (g <= gr))[0]
print("  local minima at theta = %s (centres 0, pi/2, pi, -pi/2), energies %s" % (np.round(th[imin], 4), np.round(g[imin], 4)))
print("  local maxima (basin boundaries) at theta = %s (nearest-centre boundaries at +-pi/4, +-3pi/4)" % np.round(th[imax], 4))
# label each grid point by the basin of the gradient flow = arc between consecutive maxima containing a minimum
lab_true = np.empty(n, dtype=int)
order = np.sort(imax)
for j in range(len(order)):
    a, b = order[j], order[(j + 1) % len(order)]
    idx = np.arange(a, b) if b > a else np.r_[np.arange(a, n), np.arange(0, b)]
    mins_in = [k for k in range(4) if np.argmin(np.abs(np.angle(np.exp(1j * (th[idx] - centers[k]))))) is not None
               and np.min(np.abs(np.angle(np.exp(1j * (th[idx] - centers[k]))))) < 1e-3]
    lab_true[idx] = mins_in[0]
lab_near = np.argmin(np.abs(np.angle(np.exp(1j * (th[:, None] - centers[None, :])))), axis=1)
for T in (0.4, 0.2, 0.1, 0.05, 0.01):
    w = np.exp(-(g - g.min()) / T)
    wt = np.array([w[lab_true == k].sum() for k in range(4)]) / w.sum()
    wn = np.array([w[lab_near == k].sum() for k in range(4)]) / w.sum()
    print("  T=%.2f: true basins %s | nearest-centre sectors %s | max diff %.1e" % (T, np.round(wt, 4), np.round(wn, 4), np.abs(wt - wn).max()))
print("  T -> 0: weights concentrate on the basin with the lowest minimum energy E_k (here the p = 0.4 well)")
