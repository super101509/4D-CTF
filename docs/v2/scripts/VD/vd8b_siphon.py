"""VD-8b: can velocity-space gyroscopic coupling ('siphoning' into a strongly damped mode) accelerate barrier escape?

(1) Langer regime, any dimension: lambda_+(G) <= lambda_+(0) for M > 0, Gamma >= 0 (heterogeneous allowed), index-1 H_s,
    G skew.  Random tests in n = 2..5 with heterogeneous Gamma and non-diagonal H_s.
(2) Energy-diffusion (low-friction) regime: Langevin MFPT, barrier coordinate x weakly damped (gamma_x), transverse
    harmonic y strongly damped (gamma_y), Lorentz coupling b (G = b J).  Compares b = 0 with b > 0.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np

rng = np.random.default_rng(1)


def lam_plus(M, Gam, H, G):
    n = M.shape[0]
    # companion linearisation of det(M l^2 + (Gam - G) l + H) = 0
    Mi = np.linalg.inv(M)
    A = np.block([[np.zeros((n, n)), np.eye(n)], [-Mi @ H, -Mi @ (Gam - G)]])
    ev = np.linalg.eigvals(A)
    re = ev[np.abs(ev.imag) < 1e-9].real
    return re.max()


worst = -np.inf
for trial in range(20000):
    n = rng.integers(2, 6)
    Q = np.linalg.qr(rng.standard_normal((n, n)))[0]
    ev = np.exp(rng.uniform(-2, 2, n)); ev[0] = -ev[0]
    H = Q @ np.diag(ev) @ Q.T
    A_ = rng.standard_normal((n, n)); M = A_ @ A_.T + 0.1 * np.eye(n)
    Gam = np.diag(np.exp(rng.uniform(-5, 2, n)))
    S = rng.standard_normal((n, n)) * np.exp(rng.uniform(-3, 3)); G = S - S.T
    worst = max(worst, lam_plus(M, Gam, H, G) / lam_plus(M, Gam, H, np.zeros((n, n))))
print(f"(1) Langer unstable rate, 20000 random (n=2..5, M>0, heterogeneous Gamma, index-1 H_s, skew G): "
      f"max lambda_+(G)/lambda_+(0) = {worst:.9f}")


def mfpt(b, gx, gy, n=2000, dt=0.01, Tmax=6000.0, T=0.25, seed=0):
    r = np.random.default_rng(seed)
    x = -np.ones(n); y = np.zeros(n)
    vx = np.sqrt(T) * r.standard_normal(n); vy = np.sqrt(T) * r.standard_normal(n)
    t_hit = np.full(n, np.nan); alive = np.ones(n, bool); t = 0.0
    ex, ey = np.exp(-gx * dt), np.exp(-gy * dt)
    cb, sb = np.cos(b * dt), np.sin(b * dt)
    while t < Tmax and alive.any():
        fx = -4 * x * (x * x - 1); fy = -2.0 * y
        vx += 0.5 * dt * fx; vy += 0.5 * dt * fy
        x += 0.5 * dt * vx; y += 0.5 * dt * vy
        vx, vy = cb * vx - sb * vy, sb * vx + cb * vy          # exact Lorentz rotation (M = I)
        vx = ex * vx + np.sqrt((1 - ex * ex) * T) * r.standard_normal(n)
        vy = ey * vy + np.sqrt((1 - ey * ey) * T) * r.standard_normal(n)
        x += 0.5 * dt * vx; y += 0.5 * dt * vy
        fx = -4 * x * (x * x - 1); fy = -2.0 * y
        vx += 0.5 * dt * fx; vy += 0.5 * dt * fy
        t += dt
        newly = alive & (x > 0.8)
        t_hit[newly] = t; alive &= ~newly
    return np.nanmean(t_hit), np.mean(~np.isnan(t_hit))


print("(2) Langevin MFPT, E = (x^2-1)^2 + y^2, T = 0.25 (barrier/T = 4), M = I")
for gx, gy in [(0.02, 2.0), (1.0, 1.0)]:
    for b in [0.0, 0.5, 1.5]:
        m_, f_ = mfpt(b, gx, gy)
        print(f"   gamma_x={gx:5.2f} gamma_y={gy:4.1f} b={b:3.1f}: MFPT = {m_:8.1f} (escaped fraction {f_:.3f})")
