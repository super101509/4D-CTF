"""VB-1c: one candidate reading of the undefined 'fifth-order polar-factor' bound.
psi(t) = atan2(t, 1 - t^2/2) = t + t^3/6 - t^5/20 - t^7/56 + ...   (polar angle of T2 in a plane of angle t)
Matrix form: Delta2(A) = A - A^3/6 - A^5/20 + ...  (A^2 = -t^2 on each plane).
Candidate: ||Delta2(A) - A + A^3/6||_F <= c5 ||A||_F^5.  Single plane: f(t) := t + t^3/6 - psi(t) >= 0, need sup f(t)/t^5.
Power mean: ||.||_F^2 = 2 sum f(t_j)^2 <= 2 K^2 sum t_j^10 <= 2 K^2 (sum t^2)^5,  ||A||_F^5 = 2^{5/2} (sum t^2)^{5/2}
=> c5 = K / 4 with K = sup_t f(t)/t^5."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import mpmath as mp
mp.mp.dps = 60
def psi(t): return mp.atan2(t, 1 - t * t / 2)
def f(t): return t + t ** 3 / 6 - psi(t)
ts = [mp.mpf(10) ** e for e in np.linspace(-4, 2, 6001)]
vals = [f(t) / t ** 5 for t in ts]
i = int(np.argmax([float(v) for v in vals]))
tstar = mp.findroot(lambda t: mp.diff(lambda x: f(x) / x ** 5, t), ts[i])
K = f(tstar) / tstar ** 5
print(f"f(t) >= 0 on grid: {min(float(f(t)) for t in ts) >= 0}")
print(f"f(t)/t^5 -> 1/20 = 0.05 as t->0 (value at 1e-4: {float(vals[0]):.9f}); sup K = {float(K):.9f} at t* = {float(tstar):.6f}")
print(f"=> single plane |psi - t - t^3/6| <= {float(K):.6f} t^5 (the constant 1/20 is FALSE: ratio f/(t^5/20) = {float(20*K):.6f} at t*)")
print(f"=> matrix: ||Delta2(A) - A + A^3/6||_F <= {float(K/4):.6f} ||A||_F^5   (1/80 = 0.0125 would be false by the same factor)")
rng = np.random.default_rng(5)
worst = 0.0
for _ in range(3000):
    k = rng.integers(1, 6); t = [mp.mpf(float(x)) for x in rng.uniform(0, rng.choice([0.05, 0.5, 2.0, 4.0]), size=k)]
    num = mp.sqrt(2 * sum(f(x) ** 2 for x in t)); nA = mp.sqrt(2 * sum(x * x for x in t))
    if nA > 0:
        worst = max(worst, float(num / (K / 4 * nA ** 5)))
print(f"multi-plane random (k <= 5): max ||Delta2 - A + A^3/6||_F / ((K/4)||A||_F^5) = {worst:.6f} (<= 1)")
