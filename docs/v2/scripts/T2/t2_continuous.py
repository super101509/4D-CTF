"""Chapter 2, Theorems 2.1-2.2 (continuous regeneration flow, unloaded and loaded).

Checks
 (1) first-variation formula  ds/dt = -eta mu R(s; Omega_hat)  along U' = -eta grad E   (finite differences)
 (2) comparison:  s(t) <= sigma(t),  sigma' = -eta mu g(sigma/sqrt2),  sigma(0) = s0     (DOP853 flows,
     random + adversarial starts, d = 4, 6, 8, 16)
 (3) explicit time bounds T(s0 -> s1) = int ds / (eta mu g(s/sqrt2)), mu = 8, eta = 1
     and the coordinate-plane exact time for comparison; asymptotic rate eta*mu
 (4) loaded flow U' = -eta (grad E + tau(t)), ||tau||_F <= eps mu / sqrt2, with the adversarial torque
     tau = -(eps mu/sqrt2) * grad s (pushes radially outward): s' <= -(eta mu/sqrt2)(Gam(s) - eps),
     attraction of [0, s_-(eps)], time bounds.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from scipy.linalg import expm
from t2lib import (SQ2, g, gs, Gam, Rcp, constants, skew, gradE, dF_I, log_orth, radial_R,
                   rand_skew, vec2skew, Delta4)

np.set_printoptions(precision=6)
C = constants()
mu, eta = 8.0, 1.0
s_in, s_xc, s_crit, s_opt = C['s_in'], C['s_exit_conv'], C['s_crit'], C['s_opt']
print("=== constants ===")
print(f"s_crit = {s_crit:.9f} (phi_crit = {np.degrees(C['phi_crit']):.6f} deg); s_opt = {s_opt:.9f};"
      f" eps_prov = {C['eps_prov']:.9f}")
print(f"s_in = {s_in:.6f}, s_exit_conv = {s_xc:.6f}, injectivity radius sqrt2*pi = {SQ2*np.pi:.6f}")

# ------------------------------------------------------------------ (1) first variation
print("\n=== (1) first-variation formula ds/dt = -eta mu R ===")
rng = np.random.default_rng(11)
worst = 0.0
for trial in range(300):
    d = int(rng.choice([3, 4, 6, 8, 12]))
    Om = rand_skew(rng, d, ['haar', 'planes', 'coord'][trial % 3])
    s0 = rng.uniform(0.05, 1.05)
    U = expm(s0 * Om)
    G = gradE(U, mu)
    R, s = radial_R(U)
    dt = 1e-6
    sp = dF_I(U @ expm(-eta * dt * U.T @ G))
    sm = dF_I(U @ expm(+eta * dt * U.T @ G))
    fd = (sp - sm) / (2 * dt)
    worst = max(worst, abs(fd + eta * mu * R) / (1 + abs(eta * mu * R)))
print(f"300 random states (d in 3..12, s in [0.05,1.05]): max rel. |FD ds/dt + eta mu R| = {worst:.2e}")

# ------------------------------------------------------------------ (3) time bounds
print("\n=== (3) explicit time bounds, mu = 8, eta = 1 ===")


def T_cert(s0, s1, mu=mu, eta=eta):
    return quad(lambda s: 1.0 / (eta * mu * gs(s)), s1, s0, limit=200, epsabs=1e-13, epsrel=1e-12)[0]


def T_cp(s0, s1, mu=mu, eta=eta):
    # coordinate plane: tan(sqrt2 s(t)) = exp(-eta mu t) tan(sqrt2 s0)  (valid for sqrt2 s < pi/2)
    return np.log(np.tan(SQ2 * s0) / np.tan(SQ2 * s1)) / (eta * mu)


for (a, b, lab) in [(s_in, s_xc, "entry 0.968339 -> exit-guarantee 0.454379"),
                    (s_in, C['s_out'], "entry -> forward exit radius 0.493585"),
                    (s_in, s_opt, "entry -> s_opt"),
                    (0.9, s_xc, "0.9 -> 0.454379"),
                    (s_xc, 1e-3, "0.454379 -> 1e-3"),
                    (0.69276, s_xc, "s_acc=0.69276 -> 0.454379")]:
    tc, tp = T_cert(a, b), T_cp(a, b)
    print(f"{lab:45s}: T_cert = {tc:.6f}  (eta mu T = {eta*mu*tc:.4f});  coord-plane exact = {tp:.6f};"
          f" ratio {tc/tp:.3f}")
# fraction of certified time spent near the top
for top in [0.90, 0.95]:
    print(f"   share of T_cert(entry->0.454379) spent in s > {top}: {T_cert(s_in, top)/T_cert(s_in, s_xc):.3f}")
# coordinate-plane time from Delta4=0.96 to Delta4=0.413 (actual exit of a 1-plane state)
t1p = np.log(np.sqrt(0.96 / 0.04) / np.sqrt(0.413 / 0.587)) / mu
print(f"1-plane exact exit time (Delta4 0.96 -> 0.413): {t1p:.6f}  = {t1p/0.0025:.2f} steps of h = 0.0025")
# asymptotic rate
print("asymptotic: g(s/sqrt2)/s at s = 1e-1,1e-2,1e-3:", [float(gs(x) / x) for x in [1e-1, 1e-2, 1e-3]])
# uniform exponential rate on [0, s0]: kappa(s0) = g(s0/sqrt2)/s0 (g(phi)/phi decreasing)
ss = np.linspace(1e-4, s_crit, 20001)
rat = gs(ss) / ss
print(f"g(s/sqrt2)/s monotone decreasing on (0, s_crit]: {bool(np.all(np.diff(rat) < 0))};"
      f" kappa(s_in) = {gs(s_in)/s_in:.5f}, kappa(0.6928) = {gs(0.692763)/0.692763:.5f}")

# ------------------------------------------------------------------ (2) comparison along true flows
print("\n=== (2) comparison s(t) <= sigma(t) along exact flows (DOP853, eta = 1, mu = 8) ===")


def rhs(t, y, d, eps=0.0):
    U = y.reshape(d, d)
    G = gradE(U, mu)
    if eps > 0:
        Om = log_orth(U)
        s = np.linalg.norm(Om)
        if s > 1e-12:
            G = G - (eps * mu / SQ2) * (U @ (Om / s))      # adversarial outward torque
    return (-eta * G).ravel()


def sigma_path(s0, ts, eps=0.0):
    f = lambda t, y: [-(eta * mu / SQ2) * (Gam(y[0]) - eps)]
    sol = solve_ivp(f, (0, ts[-1]), [s0], t_eval=ts, rtol=1e-11, atol=1e-13, method='DOP853')
    return sol.y[0]


def start_state(rng, d, kind, s0):
    Om = rand_skew(rng, d, kind)
    return expm(s0 * Om)


ts = np.linspace(0, 1.2, 241)
viol = -np.inf
cnt = 0
for d in [4, 6, 8, 16]:
    ntr = 24 if d < 16 else 9
    for trial in range(ntr):
        kind = ['haar', 'planes', 'coord'][trial % 3]
        s0 = rng.uniform(0.5, s_in)
        U0 = start_state(rng, d, kind, s0)
        s0 = dF_I(U0)
        sol = solve_ivp(rhs, (0, ts[-1]), U0.ravel(), t_eval=ts, args=(d,), rtol=1e-10, atol=1e-12,
                        method='DOP853')
        sv = np.array([dF_I(sol.y[:, k].reshape(d, d)) for k in range(len(ts))])
        sig = sigma_path(s0, ts)
        viol = max(viol, np.max(sv - sig))
        mono = np.all(np.diff(sv) <= 1e-9)
        if not mono:
            print("   non-monotone s(t) found!", d, kind)
        cnt += 1
print(f"{cnt} flows (d = 4,6,8,16; Haar / multi-plane / coordinate-plane starts, s0 in [0.5, 0.968]):")
print(f"   max_t [s(t) - sigma(t)] = {viol:+.3e}   (<= 0: comparison holds)")
# coordinate plane: sigma vs exact
sv_cp = np.arctan(np.exp(-mu * ts) * np.tan(SQ2 * s_in)) / SQ2
sig = sigma_path(s_in, ts)
print(f"   coordinate plane from s_in: s(0.2206) = {np.interp(0.2206, ts, sv_cp):.4f} vs sigma = "
      f"{np.interp(0.2206, ts, sig):.4f}; sigma reaches 0.454379 at t = {np.interp(-s_xc, -sig, ts):.4f}")

# adversarial search for the slowest direction at the entry radius (maximise s(t*) at t* = 0.1)
print("\n   adversarial: maximise s(t=0.1) over unit directions at s0 = s_in (d = 4, 6), Nelder-Mead")
from scipy.optimize import minimize
for d in [4, 6]:
    m = d * (d - 1) // 2

    def obj(x):
        U0 = expm(s_in * vec2skew(x, d))
        sol = solve_ivp(rhs, (0, 0.1), U0.ravel(), args=(d,), rtol=1e-9, atol=1e-11, method='DOP853')
        return -dF_I(sol.y[:, -1].reshape(d, d))
    best = None
    for r in range(6):
        res = minimize(obj, rng.standard_normal(m), method='Nelder-Mead',
                       options={'maxiter': 600, 'xatol': 1e-6, 'fatol': 1e-9})
        if best is None or res.fun < best.fun:
            best = res
    s_adv = -best.fun
    s_cp = np.arctan(np.exp(-mu * 0.1) * np.tan(SQ2 * s_in)) / SQ2
    sig01 = sigma_path(s_in, np.array([0, 0.1]))[-1]
    print(f"   d={d}: worst s(0.1) = {s_adv:.6f}; coordinate plane = {s_cp:.6f}; bound sigma(0.1) = {sig01:.6f}")

# ------------------------------------------------------------------ (4) loaded flow
print("\n=== (4) loaded flow: s' <= -(eta mu/sqrt2)(Gam(s) - eps) ===")
for eps in [0.1, 0.25, 0.4, 0.45, 0.48]:
    sm = brentq(lambda s: Gam(s) - eps, 1e-9, s_opt)
    spl = brentq(lambda s: Gam(s) - eps, s_opt, s_crit)
    tb = quad(lambda s: SQ2 / (eta * mu * (Gam(s) - eps)), 1.05 * sm, min(s_in, 0.98 * spl))[0]
    print(f"eps = {eps:.2f}: s_-(eps) = {sm:.6f} (<= 1.090373 eps = {1.090373*eps:.6f}),"
          f" s_+(eps) = {spl:.6f}; T(min(s_in,0.98 s_+) -> 1.05 s_-) <= {tb:.4f}")
# concavity of Gam on [0, s_opt]  (needed for s_-(eps) <= (s_opt/eps_prov) eps)
ss = np.linspace(0, s_opt, 20001)
d2 = np.gradient(np.gradient(Gam(ss), ss), ss)
print(f"Gam'' max on [0, s_opt] = {d2[5:-5].max():.4e} (< 0: concave);"
      f" s_opt/eps_prov = {s_opt/C['eps_prov']:.6f}")
# exit gate under load: needs s_-(eps) < s_exit_conv  <=>  eps < Gam(s_exit_conv)
print(f"exit gate reachable under load iff eps < Gam(0.454379) = {Gam(s_xc):.6f}")
# simulated loaded flows with adversarial radial torque
viol = -np.inf
for d in [4, 6, 8]:
    for trial in range(8):
        eps = rng.uniform(0.05, 0.45)
        spl = brentq(lambda s: Gam(s) - eps, s_opt, s_crit)
        s0 = rng.uniform(0.3, min(s_in, 0.97 * spl))
        U0 = start_state(rng, d, ['haar', 'planes', 'coord'][trial % 3], s0)
        s0 = dF_I(U0)
        sol = solve_ivp(rhs, (0, 1.0), U0.ravel(), t_eval=ts[ts <= 1.0], args=(d, eps), rtol=1e-10,
                        atol=1e-12, method='DOP853')
        sv = np.array([dF_I(sol.y[:, k].reshape(d, d)) for k in range(sol.y.shape[1])])
        sig = sigma_path(s0, ts[ts <= 1.0], eps)
        viol = max(viol, np.max(sv - sig))
print(f"24 loaded flows (adversarial outward torque, eps in [0.05,0.45]): max [s(t) - sigma_eps(t)] = {viol:+.3e}")

# ------------------------------------------------------------------ explicit exponential envelope
print("\n=== explicit exponential envelope: s(t) <= K(s0) s0 exp(-eta mu t), K = exp(int_0^s0 (1/g - 1/s) ds) ===")
for s0 in [C['s_out'], 0.692763, s_in, 0.98]:
    c = quad(lambda s: 1.0 / gs(s) - 1.0 / s, 0, s0, limit=200)[0]
    print(f"s0 = {s0:.6f}: c(s0) = {c:.6f}, K(s0) = {np.exp(c):.6f}")

# ------------------------------------------------------------------ cross-checks with v2.0 numbers
print("\n=== cross-checks with v2.0 constants ===")
print(f"s_opt/eps_prov = {s_opt / C['eps_prov']:.7f};  phi_opt = {np.degrees(C['phi_opt']):.4f} deg;"
      f"  phi_crit = {np.degrees(C['phi_crit']):.6f} deg")
for eps in [0.0125, 0.0401, 0.4296]:
    sm = brentq(lambda s: Gam(s) - eps, 1e-12, s_opt)
    spl = brentq(lambda s: Gam(s) - eps, s_opt, s_crit)
    print(f"eps = {eps:.4f}: s_-(eps) = {sm:.6f} (eps/sqrt2 = {eps/SQ2:.6f}), s_+(eps) = {spl:.6f}")
print(f"Gam(s_in) = {Gam(s_in):.6f};  Gam(s_acc = {C['s_acc']:.6f}) = {Gam(C['s_acc']):.6f};"
      f"  Gam(s_exit_conv) = {Gam(s_xc):.6f}")
# concavity of Gam on [0, pi/(2 sqrt2)] from the closed form g''(phi) = sqrt2(-3 sin2phi - 2 sin4phi - 2 phi cos2phi)
ph = np.linspace(1e-6, np.pi / 4, 200001)
g2 = SQ2 * (-3 * np.sin(2 * ph) - 2 * np.sin(4 * ph) - 2 * ph * np.cos(2 * ph))
hh = 1e-4
g2fd = (g(ph[1000:-1000:997] + hh) - 2 * g(ph[1000:-1000:997]) + g(ph[1000:-1000:997] - hh)) / hh ** 2
print(f"closed-form g'' vs FD: max abs diff = {np.max(np.abs(g2[1000:-1000:997] - g2fd)):.2e};"
      f" max g'' on (0, pi/4] = {np.max(g2):.3e} (< 0: Gam concave on the whole Voronoi radius)")
print(f"elementary pi/8 bound of v2.0 Sec. 4.1: Gam(sqrt2*pi/8) = {Gam(SQ2*np.pi/8):.8f};"
      f"  max Gam = {Gam(s_opt):.8f};  s_crit < pi/(2 sqrt2) = {np.pi/(2*SQ2):.6f}")
print(f"theta_max at exit: s_out/sqrt2 = {np.degrees(C['s_out']/SQ2):.4f} deg;"
      f" s_out without eps4 = {C['s_out_noeps']:.6f}; v2.0 value 0.493649 <-> Delta4 = {np.sin(SQ2*0.493649)**2:.6f}")
