"""H37: normalizability of exp(-E/T) in the gate logits q (Theorem 6.10, C.9).
E depends on q_e only through wbar = sigma(q_e):
  E_s     = c2/2 * (w_min + dw*sigma(q)) * S            (S = |phi_i - U phi_j|^2 >= 0, fixed)
  E_gate  = mu_w * KL(sigma(q) || sigma(q0))             (eq. 3.10)
Check: (a) E bounded as q -> +-inf; (b) gradient (Prop 3.20(3)) -> 0;
(c) Z_R = int_{-R}^{R} exp(-E/T) dq grows linearly in R (Z = inf);
(d) overdamped Langevin dq = -eta dE/dq dt + sqrt(2 T eta) dW: <q^2> keeps growing.
"""
import numpy as np
from scipy.integrate import quad

sig = lambda q: 1 / (1 + np.exp(-q))


def KL(p, p0):
    return p * np.log(p / p0) + (1 - p) * np.log((1 - p) / (1 - p0))


c2, wmin, dw, S, mu_w, q0, T = 1.0, 0.1, 1.0, 0.5, 2.0, 0.3, 0.7


def E(q):
    p = sig(q)
    p = np.clip(p, 1e-300, 1 - 1e-16)
    return c2 / 2 * (wmin + dw * p) * S + mu_w * KL(p, sig(q0))


def dE(q):  # analytic: wbar(1-wbar)[c2 dw S/2 + mu_w (q-q0)]  (Prop. 3.20(3))
    p = sig(q)
    return p * (1 - p) * (c2 * dw * S / 2 + mu_w * (q - q0))


for q in (-40, -20, -5, 0, 5, 20, 40):
    print(f'q={q:4d}: E={E(q):.6f}, dE/dq={dE(q):.3e}')
p0 = sig(q0)
print('limits: E(+inf) =', c2 / 2 * (wmin + dw) * S + mu_w * np.log(1 / p0),
      ' E(-inf) =', c2 / 2 * wmin * S + mu_w * np.log(1 / (1 - p0)))
# FD check of gradient formula
h = 1e-6
for q in (-3.0, 0.7, 4.0):
    print(f'grad check q={q}: FD={(E(q + h) - E(q - h)) / (2 * h):.8f}, analytic={dE(q):.8f}')
for R in (10, 100, 1000, 10000):
    val = quad(lambda q: np.exp(-E(q) / T), -R, R, limit=500, points=[0.0])[0]
    print(f'Z_R (R={R:5d}) = {val:.4f},  Z_R/(2R) = {val / (2 * R):.5f}')

# (d) Langevin
rng = np.random.default_rng(1)
eta, dt, nsteps, nchains = 1.0, 0.01, 200000, 400
q = np.zeros(nchains)
checkpoints = {1000, 10000, 50000, 100000, 200000}
for n in range(1, nsteps + 1):
    q += -eta * dE(q) * dt + np.sqrt(2 * T * eta * dt) * rng.standard_normal(nchains)
    if n in checkpoints:
        print(f't={n * dt:7.0f}: mean q^2 = {np.mean(q ** 2):10.2f}  (free diffusion 2*T*eta*t = {2 * T * eta * n * dt:10.2f}),'
              f' frac |q|>10 = {np.mean(np.abs(q) > 10):.2f}')
