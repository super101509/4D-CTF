"""VD-10: 'continuous payload drifts as Theta(sqrt(N) sigma)' (v2.0 section 1 hard boundary 2) -- which model?

Error recursion e_{n+1} = A_n e_n + xi_n (e = deviation of a stored continuous payload from its ideal value),
xi_n = sigma * standard Gaussian in R^d (plus bias b where stated), N steps, 4000 Monte-Carlo runs.
 (i)   neutral isometries A_n in O(d) (random rotations), unbiased i.i.d. noise  -> RMS ||e_N|| = sigma sqrt(N d) exactly;
 (ii)  contraction A = a I (|a| < 1)                                             -> RMS bounded by sigma sqrt(d/(1-a^2));
 (iii) identity transport + systematic bias b per step (e.g. biased rounding)     -> drift ~ N b (linear);
 (iv)  expansion A = (1+eps) I                                                   -> exponential growth;
 (v)   discrete bistable attractor x' = x - h V'(x) + noise, V = (x^2-1)^2 / 4    -> error bounded, rare flips;
 (vi)  ring attractor (radial restoring, angular neutral)                         -> angular RMS ~ sqrt(N).
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.stats import special_ortho_group

rng = np.random.default_rng(0)
d, sigma, runs = 4, 0.01, 4000
Ns = [10, 100, 1000, 4000]


def simulate(kind, N):
    e = np.zeros((runs, d))
    Rs = [special_ortho_group.rvs(d, random_state=rng) for _ in range(16)]
    for n in range(N):
        if kind == 'neutral':
            e = e @ Rs[n % 16].T
        elif kind == 'contract':
            e = 0.9 * e
        elif kind == 'expand':
            e = 1.01 * e
        e = e + sigma * rng.standard_normal((runs, d))
        if kind == 'bias':          # identity transport, systematic error 0.1 sigma per step in a fixed direction
            e = e + 0.1 * sigma * np.ones(d) / np.sqrt(d)
    return np.sqrt(np.mean(np.sum(e * e, 1)))


for kind in ['neutral', 'contract', 'bias', 'expand']:
    out = []
    for N in Ns:
        out.append(simulate(kind, N))
    ref = [sigma * np.sqrt(N * d) for N in Ns]
    print(f" {kind:9s}: RMS||e_N|| for N={Ns}: {np.round(out, 5)};  ratio to sigma sqrt(N d): {np.round(np.array(out) / ref, 3)}")

# (v) bistable attractor: payload = sign (discrete); noise per step sigma_b; count flips
h = 0.1
for sb in [0.30, 0.25, 0.20]:
    x = np.ones(runs)
    flips = np.zeros(runs)
    for n in range(20000):
        xn = x - h * x * (x * x - 1) + sb * np.sqrt(h) * rng.standard_normal(runs)
        flips += (np.sign(xn) != np.sign(x))
        x = xn
    print(f" bistable (noise {sb}): after 20000 steps, mean |x - sign(x)| = {np.mean(np.abs(x - np.sign(x))):.4f}, "
          f"mean sign crossings per run = {flips.mean():.4f}")
# (vi) ring attractor: radial restoring force, angular neutral
z = np.ones(runs, complex)
for N in [100, 1000, 10000]:
    z = np.ones(runs, complex)
    for n in range(N):
        z = z + 0.2 * z * (1 - np.abs(z) ** 2) + sigma * (rng.standard_normal(runs) + 1j * rng.standard_normal(runs))
    print(f" ring     : N={N:6d}: RMS angle = {np.sqrt(np.mean(np.angle(z) ** 2)):.5f}  (sigma sqrt(N) = {sigma * np.sqrt(N):.5f}); "
          f"RMS radial error = {np.sqrt(np.mean((np.abs(z) - 1) ** 2)):.5f}")
