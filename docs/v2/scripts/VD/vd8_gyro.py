"""VD-8: v2.0 section 3.2 (Lorentz force and Kramers escape; RG scaling laws).

(a) 1-D: so(1) = {0}, so G v = 0 identically.
(b) 2-D saddle with Hessian diag(-a, c): Langer unstable rate lambda_+ = positive root of
      det(m lam^2 I + lam (gamma I - b J) + H_s) = 0     (underdamped, Lorentz force b J v),
    overdamped limits: drift -(gamma I - b J)^{-1} grad E (Lorentz) vs -(I + j J) grad E / gamma (position circulation).
    The Gibbs measure is invariant in all cases; prefactor sqrt(det H_min / |det H_s|) unchanged, so the rate ratio is
    lambda_+(b)/lambda_+(0).
(c) Langevin simulation of a 2-D double well with a magnetic Lorentz force: mean first-passage times vs b.
(d) sympy: volume-matched scaling laws -> mass-normalised damping, damping ratio, natural frequency per level.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import sympy as sp

J = np.array([[0.0, -1.0], [1.0, 0.0]])

print("=== (b) Langer unstable rate at a 2-D saddle diag(-a, c) ===")


def lam_plus_underdamped(a, c, gam, b, m=1.0):
    # det = (m l^2 + gam l - a)(m l^2 + gam l + c) + b^2 l^2
    p1 = np.poly1d([m, gam, -a]); p2 = np.poly1d([m, gam, c])
    poly = p1 * p2 + np.poly1d([b * b, 0, 0])
    r = poly.r
    r = r[np.abs(r.imag) < 1e-9].real
    return r.max()


def lam_plus_overdamped_lorentz(a, c, gam, b):
    Mob = np.linalg.inv(gam * np.eye(2) - b * J)
    ev = np.linalg.eigvals(-Mob @ np.diag([-a, c]))
    return ev.real.max()


def lam_plus_overdamped_curl(a, c, gam, j):
    ev = np.linalg.eigvals(-(np.eye(2) + j * J) @ np.diag([-a, c]) / gam)
    return ev.real.max()


worst = -np.inf
rng = np.random.default_rng(0)
for _ in range(20000):
    a, c, gam = np.exp(rng.uniform(-3, 3, 3))
    b = np.exp(rng.uniform(-4, 4))
    r0 = lam_plus_underdamped(a, c, gam, 0.0)
    rb = lam_plus_underdamped(a, c, gam, b)
    worst = max(worst, rb / r0)
print(f" underdamped, 20000 random (a, c, gamma, b): max lambda_+(b)/lambda_+(0) = {worst:.6f}  (< 1: Lorentz force slows escape)")
for a, c, gam in [(1, 1, 1), (1, 4, 0.2), (2, 1, 5)]:
    row = []
    for b in [0, 0.5, 1, 2, 5]:
        row.append(lam_plus_underdamped(a, c, gam, b) / lam_plus_underdamped(a, c, gam, 0))
    od = [lam_plus_overdamped_lorentz(a, c, gam, b) / lam_plus_overdamped_lorentz(a, c, gam, 0) for b in [0, 0.5, 1, 2, 5]]
    cu = [lam_plus_overdamped_curl(a, c, gam, j) / lam_plus_overdamped_curl(a, c, gam, 0) for j in [0, 0.5, 1, 2, 5]]
    print(f" a={a} c={c} gamma={gam}: underdamped Lorentz ratio (b=0,.5,1,2,5) = {np.round(row, 4)}; overdamped Lorentz = {np.round(od, 4)};"
          f" overdamped position-circulation (j=0,.5,1,2,5) = {np.round(cu, 4)}")

print("\n=== (c) Langevin MFPT, E = h (x^2-1)^2 + (k/2) y^2, h = 1, k = 2, T = 0.25 (barrier/T = 4), m = 1, gamma = 1 ===")


def mfpt(b, n=3000, dt=0.004, Tmax=4000.0, seed=0, gam=1.0, T=0.25, mode='lorentz'):
    r = np.random.default_rng(seed)
    x = np.full(n, -1.0) + 0.05 * r.standard_normal(n)
    y = 0.05 * r.standard_normal(n)
    vx = np.sqrt(T) * r.standard_normal(n); vy = np.sqrt(T) * r.standard_normal(n)
    t_hit = np.full(n, np.nan)
    alive = np.ones(n, bool)
    t = 0.0
    s = np.sqrt(2 * gam * T * dt)
    while t < Tmax and alive.any():
        fx = -4 * x * (x * x - 1); fy = -2.0 * y
        # BAOAB-like: half kick, drift, O-U with Lorentz rotation, drift, half kick
        vx += 0.5 * dt * fx; vy += 0.5 * dt * fy
        x += 0.5 * dt * vx; y += 0.5 * dt * vy
        # exact rotation by the Lorentz force for dt (dv/dt = b J v)
        cb, sb = np.cos(b * dt), np.sin(b * dt)
        vx, vy = cb * vx - sb * vy, sb * vx + cb * vy
        e = np.exp(-gam * dt)
        vx = e * vx + np.sqrt((1 - e * e) * T) * r.standard_normal(n)
        vy = e * vy + np.sqrt((1 - e * e) * T) * r.standard_normal(n)
        x += 0.5 * dt * vx; y += 0.5 * dt * vy
        fx = -4 * x * (x * x - 1); fy = -2.0 * y
        vx += 0.5 * dt * fx; vy += 0.5 * dt * fy
        t += dt
        newly = alive & (x > 0.8)
        t_hit[newly] = t
        alive &= ~newly
    done = ~np.isnan(t_hit)
    return np.nanmean(t_hit), done.mean()


for b in [0.0, 1.0, 3.0]:
    m_, frac = mfpt(b)
    print(f" b = {b}: MFPT = {m_:8.2f} (fraction escaped {frac:.3f})")
a_, c_, g_ = 8.0, 2.0, 1.0   # saddle at x = 0: E_xx = -4h = -4? (E = h(x^2-1)^2 -> E''(0) = -4h); E_yy = k = 2
for b in [0.0, 1.0, 3.0]:
    print(f"   Langer prediction ratio lambda_+(b)/lambda_+(0) with saddle diag(-4, 2), gamma=1: "
          f"{lam_plus_underdamped(4.0, 2.0, 1.0, b) / lam_plus_underdamped(4.0, 2.0, 1.0, 0.0):.4f}")

print("\n=== (d) volume-matched scaling laws ===")
z, t0, g0, k0, kap0 = sp.symbols('z tau0 gamma0 k0 kappa0', positive=True)
at, ag = sp.symbols('alpha_tau alpha_gamma', real=True)
m = 4 ** z * t0 ** 2 * sp.exp(2 * at * z)
gam = 4 ** z * g0 * sp.exp(-ag * z)
k = 4 ** z * k0                               # per-node stiffness ~ w(z) ~ 4^z (volume matched)
gt = sp.simplify(gam / m)
zeta = sp.simplify(gam / (2 * sp.sqrt(m * k)))
omega = sp.simplify(sp.sqrt(k / m))
print(" gamma~(z) = gamma/m =", sp.simplify(sp.powsimp(gt, force=True)))
print(" damping ratio zeta(z) = gamma/(2 sqrt(m k)) =", sp.simplify(sp.powsimp(zeta, force=True)))
print(" natural frequency omega(z) = sqrt(k/m) =", sp.simplify(sp.powsimp(omega, force=True)))
print(" Pe_gyro(z) := kappa(z)/gamma(z) with kappa(z) = 4^z kappa0:", sp.simplify(4 ** z * kap0 / gam))
sol = sp.solve([sp.Eq(sp.diff(sp.log(gt), z), 0), sp.Eq(sp.diff(sp.log(zeta), z), 0)], [at, ag], dict=True)
print(" homogeneous gamma~ AND level-independent damping ratio  <=>", sol)
