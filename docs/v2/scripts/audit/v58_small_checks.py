"""V5-V8 audit small checks of v2.0 statements (all printed to stdout).
1) speedup <-> rho_W conversions for the v2.0 AG-MG ranges;
2) log-det anchor peak-torque angle theta_peak = arccos(-1/c_U) (v2.0 quotes 155.38 deg without c_U);
3) (moved to v58_lse_bound.py: min of -(1/b) LSE(b K x) + (g/2)|x|^2 lies in [-Kmax^2/(2g) - ln M/b, -Kmax^2/(2g)]);
4) Higgs anti-blur barrier with A = alpha I: (lam-alpha)^2/(4 lam), not lam/4 (sympy);
5) Gaussian closed-form coarse integration is biased for a quartic (anharmonic) coarse energy;
6) Psi_R-saturated quadratic term gives a non-normalisable Gibbs factor (truncated integral grows like rho^d);
7) S_15 -> B_16^+ (P_sigma (+) sgn sigma) has det +1 and is faithful (relevant to GFRB with d_m = 16)."""
import numpy as np, sympy as sp_, itertools, math
from scipy.optimize import minimize
from scipy.special import logsumexp
from scipy import integrate

rho_bare = (1 - 0.14 * 0.01) ** 4
print("1) rho_W implied by quoted per-cycle speedups (ln rho_W / ln rho_bare):")
for s in [84.0, 83.6, 143.6, 143.5, 100.2, 102.3]:
    print(f"   {s:6.1f}x -> rho_W = {rho_bare ** s:.4f}")

print("2) theta_peak = arccos(-1/c_U):")
for cU in [1.01, 1.1, 1.5, 2.0, 5.0]:
    print(f"   c_U={cU}: {np.degrees(np.arccos(-1 / cU)):.2f} deg")
# confirm by brute force on the single-plane log-det anchor torque  mu*sin(t)/(c+cos t)
t = np.linspace(0, np.pi, 2000001)
for cU in [1.1, 2.0]:
    f = np.sin(t) / (cU + np.cos(t))
    print(f"   brute force c_U={cU}: argmax torque = {np.degrees(t[np.argmax(f)]):.3f} deg")

print("3) log-sum-exp memory-term bounds: see v58_lse_bound.py (global multistart version)")

print("4) Higgs barrier with A = alpha I")
lam, al, r = sp_.symbols('lam alpha r', positive=True)
V = lam / 4 * (r ** 2 - 1) ** 2 + al / 2 * r ** 2
rstar2 = 1 - al / lam
barrier = sp_.simplify(V.subs(r, 0) - V.subs(r, sp_.sqrt(rstar2)))
print("   V(0) - V_min =", sp_.factor(barrier), "; equals lam/4 only if alpha = 0")

print("5) Gaussian closed form vs exact conditional for anharmonic coarse energy E(c)=a c^2/2 + l c^4/4, T=1")
for a, l in [(1.0, 0.0), (1.0, 0.05), (1.0, 0.5), (0.01, 0.05)]:
    Z = integrate.quad(lambda c: np.exp(-(a * c * c / 2 + l * c ** 4 / 4)), -np.inf, np.inf)[0]
    m2 = integrate.quad(lambda c: c * c * np.exp(-(a * c * c / 2 + l * c ** 4 / 4)), -np.inf, np.inf)[0] / Z
    print(f"   a={a}, l={l}: exact <c^2> = {m2:.5f}; Gaussian (Hessian at min) closed form = {1 / a:.5f}; rel. bias = {(1 / a - m2) / m2:+.3%}")

print("6) Psi_R-saturated quadratic: I(rho) = int_{|x|<rho} exp(-|Psi_R(x)-y|^2/(2T)) dx, d=2, R=1, T=0.1")
R, T = 1.0, 0.1
y = np.array([0.3, 0.0])
def integrand(rr, th):
    x = rr * np.array([np.cos(th), np.sin(th)])
    psi = R * x / np.sqrt(R * R + rr * rr)
    return np.exp(-np.sum((psi - y) ** 2) / (2 * T)) * rr
for rho in [1, 10, 100, 1000]:
    val = integrate.dblquad(lambda th, rr: integrand(rr, th), 0, rho, 0, 2 * np.pi, epsabs=1e-6)[0]
    print(f"   rho={rho:5d}: I = {val:.4e}, I/rho^2 = {val / rho ** 2:.4e}")

print("7) S_15 -> SO(16): sigma -> P_sigma (+) sgn(sigma)")
k = 15
rng = np.random.default_rng(1)
ok = True
for _ in range(200):
    perm = rng.permutation(k)
    P = np.eye(k)[perm]
    sgn = round(np.linalg.det(P))
    Q = np.zeros((k + 1, k + 1)); Q[:k, :k] = P; Q[k, k] = sgn
    ok &= abs(np.linalg.det(Q) - 1) < 1e-9 and np.allclose(Q @ Q.T, np.eye(k + 1))
print("   det +1 and orthogonal for 200 random permutations:", ok, "(faithful: P_sigma determines sigma)")
