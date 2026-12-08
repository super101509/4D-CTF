"""Chapter 3 (referee): independent checks of Proposition 3.6 and Proposition 3.10 plus the F29 parent-mass mechanism.

Part A  independent recomputation of h_hat_max(eps; s_opt) of Proposition 3.6 (own Gamma, own s_-, dense grid + bounded search)
Part B  greedy step-by-step adversary for discrete geodesic Euler: at every step the torque (norm eps*mu/sqrt2) is chosen
        by numerical optimisation to MAXIMISE d_F(U_{k+1}, P); start on the sphere d_F = s_opt (d = 3, 4)
Part C  adversarial search for violations of the equilibrium maximum principle (Prop. 3.10(a)) under 5A + saturation,
        NON-collinear (d = 3), random orthogonal transports, two parents with 4 children each, coarse Slot-0 link,
        random isotropic masses alpha >= 0, boundary forces of norm F_max; also the unsaturated limit (Psi = id)
Part D  F29 mechanism 1 (Slot-1 parent mass alpha_1 alone, no boundary force, so r_bound = r0): unsaturated
        (reader-F toy) and saturated (readings U and S); the worst equilibria are verified (|grad|, min Hessian eig)
Part E  overdamped flow after a 100x surge (start OUTSIDE the r_bound ball): max_i |phi_i| is non-increasing while it
        exceeds r_bound and ends below r_bound (5A + saturation)
Part F  arithmetic for the side effects with the v2.0 scaling laws m(z) = 4^z tau0^2 e^{2 alpha_tau z} (v2.0 2.2)
Run: OMP_NUM_THREADS=1 python3 -I T3_referee_checks.py      (prints only; writes nothing)
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar

SQ2 = np.sqrt(2.0)
rng = np.random.default_rng(20261208)


# ----------------------------------------------------------------------------- own constants (not from T3lib)
def k_fun(p):
    return np.cos(p) ** 3 * np.sin(p) - p * np.sin(p) ** 2


def Gam(s):
    return 2.0 * k_fun(s / SQ2)


def kp(p):
    return np.cos(p) ** 4 - 3 * np.cos(p) ** 2 * np.sin(p) ** 2 - np.sin(p) ** 2 - 2 * p * np.sin(p) * np.cos(p)


PHI_OPT = brentq(kp, 0.2, 0.6, xtol=1e-16)
S_OPT = SQ2 * PHI_OPT
EPS_PROV = Gam(S_OPT)


def s_minus(eps):
    return 0.0 if eps <= 0 else brentq(lambda s: Gam(s) - eps, 1e-300, S_OPT, xtol=1e-16)


def hmax(eps, s=S_OPT, n=200001):
    """sup over s1 in (s_-(eps), s) of min{sqrt2 s1 (Gamma(s1)-eps)/(s+eps/sqrt2)^2, (s-s1)/(s1+eps/sqrt2)}"""
    sm = s_minus(eps)
    s1 = np.linspace(sm, s, n)[1:-1]
    f = np.minimum(SQ2 * s1 * (Gam(s1) - eps) / (s + eps / SQ2) ** 2, (s - s1) / (s1 + eps / SQ2))
    i = int(np.argmax(f))
    lo, hi = s1[max(i - 1, 0)], s1[min(i + 1, len(s1) - 1)]
    res = minimize_scalar(lambda x: -min(SQ2 * x * (Gam(x) - eps) / (s + eps / SQ2) ** 2, (s - x) / (x + eps / SQ2)),
                          bounds=(lo, hi), method="bounded", options={"xatol": 1e-14})
    return -res.fun, res.x


print("=== Part A: h_hat_max(eps; s_opt), independent recomputation ===")
print(f"phi_opt = {np.degrees(PHI_OPT):.10f} deg, s_opt = {S_OPT:.10f}, eps_prov = {EPS_PROV:.10f}")
for eps in (0.0125, 0.05, 0.2, 0.3, 0.4, 0.45, 0.48):
    h, s1 = hmax(eps)
    print(f"eps={eps:<7}: h_hat_max = {h:.6f} at s1 = {s1:.6f}   (s_-(eps) = {s_minus(eps):.8f})")


# ----------------------------------------------------------------------------- Lie helpers
def skew(A):
    return 0.5 * (A - A.T)


def expm_skew(A):
    w, V = np.linalg.eigh(1j * A)
    return ((V * np.exp(-1j * w)) @ V.conj().T).real


def dF(U, V):
    a = np.angle(np.linalg.eigvals(U.T @ V))
    return float(np.sqrt(np.sum(a * a)))


def grad_disc(U, mu):
    return -mu * U @ skew(U.T @ U ** 3)


def rand_SO(d, r):
    Q, Rm = np.linalg.qr(r.standard_normal((d, d)))
    Q = Q * np.sign(np.diag(Rm))
    if np.linalg.det(Q) < 0:
        Q[:, 0] = -Q[:, 0]
    return Q


def basis_so(d):
    B = []
    for a in range(d):
        for b in range(a + 1, d):
            E = np.zeros((d, d)); E[a, b], E[b, a] = -1 / SQ2, 1 / SQ2
            B.append(E)
    return np.array(B)


print("\n=== Part B: greedy step-by-step adversary for discrete geodesic Euler (Prop. 3.6) ===")
mu = 8.0


def greedy_run(d, eps, hhat, K, r):
    Bs = basis_so(d)
    P = np.eye(d)
    A = skew(r.standard_normal((d, d))); A /= np.linalg.norm(A)
    U = expm_skew(S_OPT * A)                     # start ON the sphere d_F = s_opt (multi-plane direction)
    tnorm = eps * mu / SQ2
    h = hhat / mu                                # eta = 1
    rmax = dF(P, U)

    def nxt(c):
        Om = np.tensordot(c, Bs, axes=1)
        nrm = np.linalg.norm(Om)
        tau = U @ (tnorm * Om / nrm) if nrm > 0 else 0 * U
        G = grad_disc(U, mu) + tau
        return U @ expm_skew(-h * (U.T @ G))

    for k in range(K):
        # radial-outward guess: -tau along U log(P^T U)/|.|
        w, V = np.linalg.eig(U)
        L = skew(((V * np.log(w)) @ np.linalg.inv(V)).real)
        rr = np.linalg.norm(L)
        c_rad = -np.array([np.sum(L * Bk) for Bk in Bs]) / max(rr, 1e-300)
        best_val, best_U = -1.0, None
        starts = [c_rad, c_rad + 0.5 * r.standard_normal(len(Bs))]
        for c0 in starts:
            res = minimize(lambda c: -dF(P, nxt(c)), c0, method="Nelder-Mead",
                           options={"xatol": 1e-10, "fatol": 1e-15, "maxiter": 150 * len(Bs)})
            if -res.fun > best_val:
                best_val, best_U = -res.fun, nxt(res.x)
        U = best_U
        rmax = max(rmax, best_val)
    return rmax, dF(P, U)


for eps in (0.0125, 0.3, 0.45):
    hm, _ = hmax(eps)
    for mult in (1.0, 2.0, 3.0):
        worst = -1.0; fins = []
        for trial in range(2):
            d = (3, 4)[trial % 2]
            rm, rf = greedy_run(d, eps, mult * hm, K=25, r=np.random.default_rng(trial + 31))
            worst = max(worst, rm); fins.append(rf)
        print(f"eps={eps:<6} h_hat = {mult:g} x {hm:.6f}: max_k d_F - s_opt = {worst - S_OPT:+.3e};"
              f" final d_F in [{min(fins):.5f}, {max(fins):.5f}]")


# ----------------------------------------------------------------------------- saturation helpers
def psi(x, R):
    if np.isinf(R):
        return x
    return R * x / np.sqrt(R * R + x @ x)


def dpsi(x, R):
    if np.isinf(R):
        return np.eye(len(x))
    s2 = R * R + x @ x
    s = np.sqrt(s2)
    return (R / s) * np.eye(len(x)) - (R / (s * s2)) * np.outer(x, x)


def rbound(lam, r0, F):
    rts = np.roots([lam, 0, -lam * r0 ** 2, -F])
    return float(max(rts[np.abs(rts.imag) < 1e-9].real))


print("\n=== Part C: adversarial search, equilibrium maximum principle under 5A + common-radius saturation (d = 3) ===")
d = 3
EPSC = np.array([1.0, -1.0, 1.0, -1.0])


def make_instance(r, sat=True):
    lam = 10 ** r.uniform(-1, 1); r0 = 10 ** r.uniform(-0.5, 0.5); F = 10 ** r.uniform(-1, 1)
    R0 = 10 ** r.uniform(-1, 1) if sat else np.inf
    c2w = 10 ** r.uniform(-1, 1.5)
    alpha = r.uniform(0, 1, 10) * (r.random() < 0.5)          # isotropic masses alpha_i >= 0 (sometimes all zero)
    # nodes 0..7 children (two 2x2 blocks), 8, 9 parents (Slot-0 only: 5A)
    hor0 = [(0, 1), (2, 3), (0, 2), (1, 3), (4, 5), (6, 7), (4, 6), (5, 7), (1, 4), (3, 6)]
    Uh = [rand_SO(d, r) if r.random() < 0.5 else np.diag(r.choice([-1.0, 1.0], d)) for _ in hor0]
    Uv = [rand_SO(d, r) for _ in range(8)]
    Up = rand_SO(d, r)
    f = r.standard_normal((8, d)); f *= F / np.linalg.norm(f, axis=1, keepdims=True)   # boundary forces, |f| = F
    return dict(lam=lam, r0=r0, F=F, R0=R0, c2w=c2w, alpha=alpha, hor0=hor0, Uh=Uh, Uv=Uv, Up=Up, f=f)


def energy_grad(z, I):
    X = z.reshape(10, d)
    g = np.zeros_like(X); E = 0.0
    lam, r0, R0, c2w = I["lam"], I["r0"], I["R0"], I["c2w"]
    R1 = R0 / 2
    for i in range(10):
        n2 = X[i] @ X[i]
        E += lam / 4 * (n2 - r0 ** 2) ** 2 + 0.5 * I["alpha"][i] * n2
        g[i] += lam * (n2 - r0 ** 2) * X[i] + I["alpha"][i] * X[i]
    for i in range(8):
        E -= I["f"][i] @ X[i]; g[i] -= I["f"][i]

    def pair(i, j, U, kap, R):
        nonlocal E
        a, b = psi(X[i], R), psi(X[j], R)
        res = a - U @ b
        E += 0.5 * kap * res @ res
        g[i] += kap * dpsi(X[i], R) @ res
        g[j] -= kap * dpsi(X[j], R) @ (U.T @ res)

    for (i, j), U in zip(I["hor0"], I["Uh"]):
        pair(i, j, U, c2w, R0)                       # level-0 horizontal, R_0, weight c^2 w(0)
    for c in range(8):
        P = 8 + c // 4
        pair(P, c, I["Uv"][c], c2w * 4 / 4, R0)      # vertical Slot-0, weight c^2 w_perp(1)/4, radius R_{z_c} = R_0
    pair(8, 9, I["Up"], 4 * c2w, R1)                 # coarse Slot-0 link, weight c^2 w(1), radius R_1
    return E, g.ravel()


worst = {True: 0.0, False: 0.0}; worst_inst = {}
for trial in range(150):
    sat = trial % 3 != 0
    I = make_instance(rng, sat)
    rb = rbound(I["lam"], I["r0"], I["F"])
    for start in range(2):
        z0 = rng.standard_normal(10 * d) * rb * (1.0 if start == 0 else 5.0)
        res = minimize(energy_grad, z0, args=(I,), jac=True, method="L-BFGS-B",
                       options={"maxiter": 20000, "ftol": 1e-15, "gtol": 1e-11})
        X = res.x.reshape(10, d)
        ratio = np.max(np.linalg.norm(X, axis=1)) / rb
        if ratio > worst[sat]:
            worst[sat] = ratio; worst_inst[sat] = (I, res.x.copy())
from scipy.optimize import root
for sat in (True, False):
    I, z = worst_inst[sat]
    rb = rbound(I["lam"], I["r0"], I["F"])
    sol = root(lambda zz: energy_grad(zz, I)[1], z, jac=False, method="hybr", options={"xtol": 1e-15})
    zp = sol.x if np.linalg.norm(energy_grad(sol.x, I)[1]) < np.linalg.norm(energy_grad(z, I)[1]) else z
    gres = np.linalg.norm(energy_grad(zp, I)[1])
    Xp = zp.reshape(10, d); nr = np.linalg.norm(Xp, axis=1); i = int(np.argmax(nr)); rr_ = nr[i]
    lhs = I["lam"] * rr_ * (rr_ ** 2 - I["r0"] ** 2)
    rhs = (I["f"][i] @ Xp[i]) / rr_ if i < 8 else 0.0
    print(f"{'saturated (5A, common radius)' if sat else 'unsaturated (Psi = id, 5A)'}: max over instances of"
          f" max_i|phi_i|/r_bound = {worst[sat]:.6f}; after Newton polish |grad| = {gres:.1e},"
          f" ratio - 1 = {rr_ / rb - 1:+.3e}; at the maximising node lam r(r^2-r0^2) = {lhs:.10f} <= <f, phi^> = {rhs:.10f}"
          f" <= F_max = {I['F']:.10f}")
# targeted: try to beat 1 by optimising the boundary force directions (Nelder-Mead on the force angles) for 4 instances
best_t = 0.0
for trial in range(4):
    I = make_instance(np.random.default_rng(900 + trial), True)
    rb = rbound(I["lam"], I["r0"], I["F"])
    zbest = [rng.standard_normal(10 * d) * rb]

    def neg_ratio(theta):
        f = theta.reshape(8, d)
        f = I["F"] * f / np.linalg.norm(f, axis=1, keepdims=True)
        J = dict(I); J["f"] = f
        res = minimize(energy_grad, zbest[0], args=(J,), jac=True, method="L-BFGS-B",
                       options={"maxiter": 20000, "ftol": 1e-15, "gtol": 1e-11})
        zbest[0] = res.x
        return -np.max(np.linalg.norm(res.x.reshape(10, d), axis=1)) / rb
    res = minimize(neg_ratio, I["f"].ravel(), method="Nelder-Mead", options={"maxiter": 150})
    best_t = max(best_t, -res.fun)
print(f"force-direction optimisation (4 saturated instances): max ratio = {best_t:.6f}")


print("\n=== Part D: F29 mechanism 1 -- Slot-1 parent mass alpha_1 alone, F_max = 0 (r_bound = r0 = 1) ===")


def mass_toy(alpha1, c2w, R, mode, d=1, lam=1.0, r0=1.0, eps=(1.0, 1.0, -1.0, -1.0), x0=(1.0, 1.0, 1.0, -1.0)):
    """children x_c (Higgs), one parent Slot-1 y with (c2w/2)|Y - m|^2 + (alpha1/2)|y|^2, m = 1/4 sum eps_c Psi_R(x_c);
    mode 'unsat' (Psi = id, the reader-F toy), 'U' (children saturated, Y = y), 'S' (Y = Psi_R(y))."""
    eps = np.array(eps)
    RR = np.inf if mode == "unsat" else R

    def E(z):
        x = z[:4 * d].reshape(4, d); y = z[4 * d:]
        e = np.sum(lam / 4 * (np.sum(x * x, axis=1) - r0 ** 2) ** 2)
        m = 0.25 * sum(eps[c] * psi(x[c], RR) for c in range(4))
        Y = psi(y, RR) if mode == "S" else y
        return e + 0.5 * c2w * np.sum((Y - m) ** 2) + 0.5 * alpha1 * y @ y

    def num_grad(z, h=1e-7):
        return np.array([(E(z + h * e) - E(z - h * e)) / (2 * h) for e in np.eye(len(z))])

    best = None
    for s in range(6):
        x_init = (np.array(x0, float)[:, None] * np.ones((1, d)) / np.sqrt(d)) if s == 0 else rng.standard_normal((4, d))
        z0 = np.concatenate([x_init.ravel(), np.zeros(d)])
        res = minimize(E, z0, method="BFGS", options={"gtol": 1e-12})
        val = np.max(np.linalg.norm(res.x[:4 * d].reshape(4, d), axis=1)) / r0
        if best is None or val > best[0]:
            best = (val, res.x)
    z = best[1]
    g = num_grad(z)
    n = len(z); H = np.zeros((n, n)); hh = 1e-5
    for i in range(n):
        e = np.zeros(n); e[i] = hh
        H[:, i] = (num_grad(z + e) - num_grad(z - e)) / (2 * hh)
    H = 0.5 * (H + H.T)
    return best[0], np.linalg.norm(g), np.min(np.linalg.eigvalsh(H))


for mode in ("unsat", "U", "S"):
    for alpha1 in (0.0, 2.0, 20.0):
        for R in ((np.inf,) if mode == "unsat" else (0.5, 1.0, 3.0)):
            val, gn, mh = mass_toy(alpha1, 2.0, R, mode)
            print(f"mode={mode:5s} alpha1={alpha1:5.1f} R={R:<4}: max_c |x_c|/r_bound = {val:.6f}"
                  f"  (|grad| {gn:.1e}, min Hessian eig {mh:+.4f})")


print("\n=== Part E: overdamped flow after a 100x surge (5A + saturation, one cell + 2x2 horizontal links) ===")
d = 3
lam, r0, F, R0, c2w = 1.0, 1.0, 1.0, 1.0, 0.4
rb = rbound(lam, r0, F)
Uh = [rand_SO(d, rng) for _ in range(4)]; Uv = [rand_SO(d, rng) for _ in range(4)]
hor = [(0, 1), (2, 3), (0, 2), (1, 3)]
X = rng.standard_normal((5, d)); X *= 0.8 * rb / np.linalg.norm(X, axis=1, keepdims=True)
X[[0, 3]] *= 100.0                                       # surge at two children
f = rng.standard_normal((4, d)); f *= F / np.linalg.norm(f, axis=1, keepdims=True)
dt = 2e-5; prev = np.max(np.linalg.norm(X, axis=1)); viol = 0.0; t_in = None
rho0 = prev; t_dl = {0.01: None, 0.1: None}
for n in range(int(2.0 / dt)):
    g = np.zeros_like(X)
    for i in range(5):
        g[i] += lam * (X[i] @ X[i] - r0 ** 2) * X[i]
    g[:4] -= f
    for (i, j), U in zip(hor, Uh):
        res = psi(X[i], R0) - U @ psi(X[j], R0)
        g[i] += c2w * dpsi(X[i], R0) @ res; g[j] -= c2w * dpsi(X[j], R0) @ (U.T @ res)
    for c in range(4):
        res = psi(X[4], R0) - Uv[c] @ psi(X[c], R0)
        g[4] += c2w * dpsi(X[4], R0) @ res; g[c] -= c2w * dpsi(X[c], R0) @ (Uv[c].T @ res)
    X -= dt * g
    cur = np.max(np.linalg.norm(X, axis=1))
    if prev > rb:
        viol = max(viol, cur - prev)                    # must be <= 0 while above r_bound
    if t_in is None and cur <= rb:
        t_in = n * dt
    for dl in t_dl:
        if t_dl[dl] is None and cur <= (1 + dl) * rb:
            t_dl[dl] = (n + 1) * dt
    prev = cur
print(f"r_bound = {rb:.6f}; initial max|phi| = 100x; max increase of max|phi| while above r_bound = {viol:+.3e};"
      f" first time max|phi| <= r_bound: t = {t_in}; final max|phi|/r_bound = {prev / rb:.6f}")
# comparison bound of Prop. 3.10(b'): D+rho <= -eta_min g(rho), g(r) = lam r (r^2 - r0^2) - F_max, eta_min = 1 here
from scipy.integrate import quad
g_cmp = lambda r: lam * r * (r * r - r0 ** 2) - F
for dl in sorted(t_dl):
    Tb = quad(lambda r: 1.0 / g_cmp(r), (1 + dl) * rb, rho0, limit=200)[0]
    Tinf = quad(lambda r: 1.0 / g_cmp(r), (1 + dl) * rb, np.inf, limit=200)[0]
    print(f"time to reach max|phi| <= (1+{dl}) r_bound: observed {t_dl[dl]:.5f} <= comparison bound {Tb:.5f}"
          f" (from max|phi|(0) = {rho0:.3f}); bound uniform in the surge amplitude: {Tinf:.5f}")


print("\n=== Part F: side-effect arithmetic with the v2.0 scaling laws (v2.0 2.2) ===")
print(f"margin definitions at eps = 0.0125: eps_prov/eps = {EPS_PROV / 0.0125:.4f}; distance ratio s_opt/s_-(eps) = {S_OPT / s_minus(0.0125):.4f}")
c2, w0, R0, r, tau0, lam_h, rstar = 1.0, 0.1, 1.0, 1.0, 1.0, 1.0, 1.0
for a_tau in (0.0, 0.2):
    print(f"alpha_tau = {a_tau}:")
    for z in range(0, 7):
        m = 4.0 ** z * tau0 ** 2 * np.exp(2 * a_tau * z)
        w = 4.0 ** z * w0; Rz = 2.0 ** (-z) * R0
        kang = c2 * w * Rz ** 2 / (Rz ** 2 + r ** 2); krad = c2 * w * Rz ** 6 / (Rz ** 2 + r ** 2) ** 3
        print(f"  z={z}: omega_ang unsat = {np.sqrt(c2 * w / m):.4e}, sat = {np.sqrt(kang / m):.4e} (ratio"
              f" {np.sqrt(kang / (c2 * w)):.4e});  radial: coupling k_rad = {krad:.3e} vs Higgs 2 lam r*^2 = {2 * lam_h * rstar ** 2:.1f}")
