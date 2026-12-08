"""T6 / H37: normalisability of the Gibbs density exp(-E/T) in the gate logits q,
the three repairs (confining prior, frozen gates, compactified gates), the
score-covariance identity (v1.1 eq. 6.22) on a normalisable 2-D model, and the
two other potential non-normalisable directions in v2.0 (mem wavelet slot under the
'saturated' reading, cubic cell potential without quartic confinement).

Run: OMP_NUM_THREADS=1 python3 -I t6_h37_gibbs.py   (prints only, writes nothing)
"""
import numpy as np
from scipy.integrate import quad

rng = np.random.default_rng(20261207)
def sig(q):
    q = np.asarray(q, dtype=float)
    return np.where(q >= 0, 1.0 / (1.0 + np.exp(-np.abs(q))), np.exp(-np.abs(q)) / (1.0 + np.exp(-np.abs(q))))


def log_sigprime(q):  # ln sigma'(q) = -|q| - 2 ln(1 + e^{-|q|}), overflow-free
    q = np.abs(np.asarray(q, dtype=float))
    return -q - 2.0 * np.log1p(np.exp(-q))


def zint(f, R, c=0.0, core=60.0):
    """int_{-R}^{R} f, split around the core [c-core, c+core] for robust adaptive quadrature."""
    a, b = max(-R, c - core), min(R, c + core)
    tot = quad(f, a, b, limit=800, points=[c])[0]
    if a > -R:
        tot += quad(f, -R, a, limit=800)[0]
    if b < R:
        tot += quad(f, b, R, limit=800)[0]
    return tot


def KL(p, p0):
    p = np.clip(p, 1e-300, 1 - 1e-16)
    return p * np.log(p / p0) + (1 - p) * np.log((1 - p) / (1 - p0))


# ---------------------------------------------------------------- Part A
print("=== Part A: one comp edge, E(q) = c2/2 (w_min + dw sigma(q)) S + mu_w KL(sigma(q)||sigma(q0)) [+ kq/2 (q-q0)^2]")
c2, wmin, dw, S, mu_w, q0, T = 1.0, 0.1, 1.0, 0.5, 2.0, 0.3, 0.7


def E_q(q, kq=0.0):
    return c2 / 2 * (wmin + dw * sig(q)) * S + mu_w * KL(sig(q), sig(q0)) + 0.5 * kq * (q - q0) ** 2


p0 = sig(q0)
print("  E(+inf) = %.6f, E(-inf) = %.6f  (bounded => exp(-E/T) >= %.4f > 0 for all q)" % (
    c2 / 2 * (wmin + dw) * S + mu_w * np.log(1 / p0), c2 / 2 * wmin * S + mu_w * np.log(1 / (1 - p0)),
    np.exp(-max(c2 / 2 * (wmin + dw) * S + mu_w * np.log(1 / p0), c2 / 2 * wmin * S + mu_w * np.log(1 / (1 - p0))) / T)))
for kq in (0.0, 0.05, 1.0):
    vals = []
    for R in (10, 100, 1000, 10000):
        vals.append(zint(lambda q: np.exp(-E_q(q, kq) / T), R, q0))
    print("  kappa_q = %-5s: Z_R for R = 10,100,1e3,1e4 = %s" % (kq, ", ".join("%.4f" % v for v in vals)))
# exact stationary second moment with prior kq = 0.05 and 1.0
for kq in (0.05, 1.0):
    Z = zint(lambda q: np.exp(-E_q(q, kq) / T), 400.0, q0)
    m2 = zint(lambda q: (q - q0) ** 2 * np.exp(-E_q(q, kq) / T), 400.0, q0) / Z
    print("  kappa_q = %-5s: exact stationary E[(q-q0)^2] = %.4f (finite)" % (kq, m2))


# Langevin with and without prior (overdamped, Euler-Maruyama)
def dE_q(q, kq):
    p = sig(q)
    return p * (1 - p) * (c2 * dw * S / 2 + mu_w * (q - q0)) + kq * (q - q0)


for kq in (0.0, 0.05):
    q = np.zeros(400)
    eta, dt = 1.0, 0.01
    out = []
    for n in range(1, 200001):
        q += -eta * dE_q(q, kq) * dt + np.sqrt(2 * T * eta * dt) * rng.standard_normal(q.size)
        if n in (10000, 50000, 100000, 200000):
            out.append((n * dt, np.mean((q - q0) ** 2), np.mean(np.abs(q) > 10)))
    print("  Langevin kappa_q=%-4s: " % kq + "; ".join("t=%5.0f <(q-q0)^2>=%8.2f frac|q|>10=%.2f" % o for o in out))

# compactified gate: reference measure Lebesgue on p = sigma(q) in (0,1)
Zp = quad(lambda p: np.exp(-(c2 / 2 * (wmin + dw * p) * S + mu_w * KL(np.array(p), p0)) / T), 0, 1, limit=400)[0]
Zq = zint(lambda q: np.exp(-E_q(q) / T + log_sigprime(q)), 200.0, q0)
print("  compactified gate: Z_p = int_0^1 e^{-E(p)/T} dp = %.6f ; same in q with Jacobian sigma'(q): %.6f" % (Zp, Zq))
for qq in (5.0, 20.0, 40.0):
    eff = E_q(qq) - T * log_sigprime(qq)
    print("    effective q-potential E - T ln sigma'(q) at q=%5.1f: %.4f  (~ T|q| = %.4f + const)" % (qq, eff, T * qq))

# ---------------------------------------------------------------- Part B
print("\n=== Part B: score-covariance identity dJ/dtheta = -(1/T) Cov(L, d_theta E) on state (phi,q) in R^2, theta = q_base")
lam, b, y = 4.0, 0.8, -0.5
T2 = 0.5


def E2(ph, q, th, kq):
    return (lam / 4 * (ph ** 2 - 1) ** 2 + c2 / 2 * (wmin + dw * sig(q)) * (ph - b) ** 2
            + mu_w * KL(sig(q), sig(th)) + 0.5 * kq * (q - th) ** 2)


def dthE2(ph, q, th, kq):
    return mu_w * (sig(th) - sig(q)) + kq * (th - q)


Lfun = lambda ph, q: (ph - y) ** 2 + 0.3 * sig(q)
ph_grid = np.linspace(-3.5, 3.5, 1401)


def _moments(th, kq, R, nq, chunk=1500):
    """grid moments of the Gibbs weight on ph_grid x linspace(-R,R,nq), computed in q-chunks
    (memory-safe: at most len(ph_grid) x chunk doubles per temporary). Two passes: global
    minimum of E, then sums of w, w L, w G, w L G and of w over |q|<5."""
    qg = np.linspace(-R, R, nq)
    emin = np.inf
    for s in range(0, nq, chunk):
        PH, Q = np.meshgrid(ph_grid, qg[s:s + chunk], indexing="ij")
        emin = min(emin, E2(PH, Q, th, kq).min())
    S = np.zeros(5)
    for s in range(0, nq, chunk):
        qs = qg[s:s + chunk]
        PH, Q = np.meshgrid(ph_grid, qs, indexing="ij")
        w = np.exp(-(E2(PH, Q, th, kq) - emin) / T2)
        L = Lfun(PH, Q)
        G = dthE2(PH, Q, th, kq)
        S += [w.sum(), (w * L).sum(), (w * G).sum(), (w * L * G).sum(), w[:, np.abs(qs) < 5].sum()]
    return S / S[0]


def J_and_cov(th, kq, R, nq=6001):
    _, J, Gm, LG, _ = _moments(th, kq, R, nq)
    return J, LG - J * Gm


th0, h = 0.3, 1e-4
for kq, R in ((0.5, 40.0), (0.05, 120.0)):
    Jp, _ = J_and_cov(th0 + h, kq, R)
    Jm, _ = J_and_cov(th0 - h, kq, R)
    _, cov = J_and_cov(th0, kq, R)
    print("  kappa_q=%-4s box |q|<=%-5s: FD dJ/dtheta = %+.8f ; -(1/T)Cov = %+.8f ; |diff| = %.2e" % (
        kq, R, (Jp - Jm) / (2 * h), -cov / T2, abs((Jp - Jm) / (2 * h) + cov / T2)))
print("  kappa_q = 0 (v2.0 as written): truncated boxes |q|<=R are proper measures, but the R -> inf limit is a")
print("  mixture of the two saturated gates; finite-q states get vanishing weight:")
for R in (20.0, 200.0, 2000.0):
    nq = int(min(4 * R * 10 + 1, 40001))
    frac_mid = _moments(th0, 0.0, R, nq)[4]
    Jp, _ = J_and_cov(th0 + h, 0.0, R, nq)
    Jm, _ = J_and_cov(th0 - h, 0.0, R, nq)
    print("    R=%6.0f: P_R(|q|<5) = %.4f, J_R = %.6f, dJ_R/dtheta = %+.6f" % (R, frac_mid, J_and_cov(th0, 0.0, R, nq)[0], (Jp - Jm) / (2 * h)))

# analytic R -> inf limit: two-state mixture of saturated gates q = +inf (w = wmin+dw) and q = -inf (w = wmin)
def Jinf(th):
    num = den = 0.0
    for s in (+1, -1):
        w = wmin + dw * (1 if s > 0 else 0)
        Eplat = mu_w * (np.log(1 / sig(th)) if s > 0 else np.log(1 / (1 - sig(th))))
        f = np.exp(-(lam / 4 * (ph_grid ** 2 - 1) ** 2 + c2 / 2 * w * (ph_grid - b) ** 2) / T2)
        a = np.exp(-Eplat / T2) * f.sum()
        Lbar = ((ph_grid - y) ** 2 * f).sum() / f.sum() + (0.3 if s > 0 else 0.0)
        num += a * Lbar; den += a
    return num / den


print("    analytic saturated-gate mixture: J_inf = %.6f, dJ_inf/dtheta = %+.6f" % (
    Jinf(th0), (Jinf(th0 + h) - Jinf(th0 - h)) / (2 * h)))

# ---------------------------------------------------------------- Part C
print("\n=== Part C: other candidate non-normalisable directions in v2.0")
# C1: mem wavelet slot phi1 in R^d with lambda1=alpha1=w_par=J1=0, only coupling through
#     (a) unsaturated  c2 w/2 |phi1 - m|^2   (b) saturated  c2 w/2 |Psi_R(phi1) - m|^2
d, Rz, cw = 4, 0.5, 1.0
from math import gamma, pi
Sd = 2 * pi ** (d / 2) / gamma(d / 2)          # area of unit sphere S^{d-1}
for Rbox in (5.0, 20.0, 80.0, 320.0):
    Za = Sd * quad(lambda r: r ** (d - 1) * np.exp(-cw / 2 * r ** 2 / T), 0, Rbox, limit=400)[0]
    Zb = Sd * quad(lambda r: r ** (d - 1) * np.exp(-cw / 2 * (Rz * r) ** 2 / (Rz ** 2 + r ** 2) / T), 0, Rbox, limit=400)[0]
    print("  slot-1 (m=0), ball radius %6.1f: Z_unsat = %.4f (Gaussian limit %.4f) ; Z_sat = %.4e (>= vol(B_R) e^{-cw Rz^2/2T}, ~R^%d)" % (
        Rbox, Za, (2 * pi * T / cw) ** (d / 2), Zb, d))
# C2: cubic cell potential kappa/8 prod_r (1 - sigma_r <phi_r, e_r>) on 3 sites
kap = 1.0
for conf in ("quadratic alpha=1 only", "quartic lambda=4"):
    ts = np.array([1, 3, 10, 30, 100.0])
    vals = []
    for t in ts:
        cell = kap / 8 * (1 - t) ** 3
        on = 3 * (0.5 * 1.0 * t ** 2 if conf.startswith("quad") else 4 / 4 * (t ** 2 - 1) ** 2)
        vals.append(cell + on)
    print("  E_cell + on-site along the ray x_r = t (all three literals): %-24s: %s" % (conf, " ".join("%.3g" % v for v in vals)))
