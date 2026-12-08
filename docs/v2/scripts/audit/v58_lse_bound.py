"""Check: for f(x) = -(1/b) logsumexp(b K x) + (g/2)|x|^2 (K: M x d keys),
   -Kmax^2/(2g) - ln(M)/b  <=  min_x f(x)  <=  -Kmax^2/(2g).
Upper bound: f(k*/g) <= -|k*|^2/(2g). Lower bound: LSE <= b max_m k_m.x + ln M and k.x - g|x|^2/2 <= |k|^2/(2g).
Global min searched by BFGS from every key/g, random starts and the analytic candidate; margins reported."""
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp
rng = np.random.default_rng(0)
m_lo, m_hi, m_lo_rel = np.inf, np.inf, np.inf
for trial in range(400):
    d = int(rng.integers(2, 9)); M = int(rng.integers(1, 40))
    b = 10 ** rng.uniform(-1, 1.5); g = 10 ** rng.uniform(-1, 1)
    K = rng.standard_normal((M, d)) * 10 ** rng.uniform(-1, 1)
    if trial % 3 == 0:   # adversarial: nearly identical long keys (maximises the ln M / b gap)
        K = np.tile(K[:1], (M, 1)) + 1e-3 * rng.standard_normal((M, d))
    norms = np.linalg.norm(K, axis=1); Kmax = norms.max()
    f = lambda x: -logsumexp(b * (K @ x)) / b + 0.5 * g * (x @ x)
    gr = lambda x: -(K.T @ np.exp(b * (K @ x) - logsumexp(b * (K @ x)))) + g * x
    starts = [K[i] / g for i in range(M)] + [rng.standard_normal(d) * Kmax / g for _ in range(10)] + [K.mean(0) / g]
    best = min(minimize(f, x0, jac=gr, method='BFGS', options={'gtol': 1e-12}).fun for x0 in starts)
    lo = -Kmax ** 2 / (2 * g) - np.log(M) / b
    hi = -Kmax ** 2 / (2 * g)
    m_lo = min(m_lo, best - lo); m_hi = min(m_hi, hi - best)
    if M > 1: m_lo_rel = min(m_lo_rel, (best - lo) / (np.log(M) / b))
print(f"min (min_f - lower) = {m_lo:.3e}  (>= 0 required); smallest relative slack (min_f-lower)/(lnM/b) = {m_lo_rel:.3e}")
print(f"min (upper - min_f) = {m_hi:.3e}  (>= 0 required)")
