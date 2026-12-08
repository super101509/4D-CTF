"""Chapter 3 (second referee pass): three supplementary checks.

Part A  sub-step condition of T3_pyramid_surge.py in variants A and D. The script sub-steps the U update when
        ||eta U^T(grad E_disc + tau)||_F dt > 0.02. Rigorous bound: by Proposition 3.6 (h_hat = eta dt mu = 1.6e-3
        <= h_hat_max(0.05)) and Lemma 2.10(e) (||grad E_disc|| <= mu d_F), every step keeps d_F <= s_opt, so the
        quantity is <= eta dt mu (s_opt + eps/sqrt2); with the measured max d_F it is smaller still.
Part B  F29 mechanism 2 in isolation: collinear Toy B of T3_5A_maxprinciple.py (two cells, saturated Slot-0 and
        children, coarse Slot-0 link), WITHOUT 5A, Slot-1 parent read unsaturated (reading U), with a coarse
        horizontal Slot-1 link, and parent Slot-1 mass alpha_1 = 0 (mechanism 2 alone) versus alpha_1 = 1.
        The worst equilibria are checked by |grad| and the minimum eigenvalue of a finite-difference Hessian.
Part C  Gibbs normalisability of a free Slot-1 variable y (lambda_1 = alpha_1 = 0, no other coupling) in the wavelet
        term (kappa/2)|Y - m|^2: reading S (Y = Psi_R(y)) gives an integrand bounded below at infinity, so the
        partial integrals Z(L) = int_{|y|<=L} exp(-beta kappa/2 |Y - m|^2) dy grow like L^d; reading U converges.
Run: OMP_NUM_THREADS=1 python3 -I T3_referee2_checks.py      (prints only; writes nothing; about 1-2 min)
"""
import os
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itertools
import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.integrate import quad

SQ2 = np.sqrt(2.0)


# ------------------------------------------------------------------ constants (own implementation, chapter 1)
def kfun(p):
    return np.cos(p) ** 3 * np.sin(p) - p * np.sin(p) ** 2


def Gamma(s):
    return 2.0 * kfun(s / SQ2)


res = minimize_scalar(lambda p: -kfun(p), bounds=(0.2, 0.6), method="bounded", options={"xatol": 1e-14})
PHI_OPT = res.x
S_OPT = SQ2 * PHI_OPT
EPS_PROV = Gamma(S_OPT)


def s_minus(eps):
    return brentq(lambda s: Gamma(s) - eps, 0.0, S_OPT, xtol=1e-15)


print("=== Part A: sub-step condition of T3_pyramid_surge.py in variants A and D ===")
eta, dt, mu = 1.0, 2e-4, 8.0
h_hat = eta * dt * mu
print(f"s_opt = {S_OPT:.10f}, eps_prov = {EPS_PROV:.10f}; h_hat = eta*dt*mu = {h_hat:.3e}"
      f" (Prop. 3.6 needs h_hat <= h_hat_max(eps); h_hat_max(0.05) = 0.526231)")
for name, eps, dmeas in (("horizontal / Slot-0 (eps 0.0125)", 0.0125, 0.00852335),
                         ("Slot-1, reading S (eps 0.021875)", 0.021875, 0.00788127),
                         ("coarse Slot-1 links, variant D (eps 0.05)", 0.05, 0.0353815)):
    rig = h_hat * (S_OPT + eps / SQ2)
    meas = h_hat * (dmeas + eps / SQ2)
    print(f"  {name}: rigorous bound eta*dt*mu*(s_opt + eps/sqrt2) = {rig:.3e};"
          f" with measured max d_F = {dmeas}: {meas:.3e};  s_-(eps) = {s_minus(eps):.7f};  threshold 0.02")


print("\n=== Part B: F29 mechanism 2 alone (coarse Slot-1 link, alpha_1 = 0) vs alpha_1 = 1, saturated, no 5A ===")
rng = np.random.default_rng(11)
EPSC = np.array([1.0, -1.0, 1.0, -1.0])


def rbound(lam, r0, F):
    rts = np.roots([lam, 0, -lam * r0 ** 2, -F])
    return float(max(rts[np.abs(rts.imag) < 1e-9].real))


def make_E(lam, r0, c2w, wc, R, sA, sB, F, alpha1):
    fA = F * np.array(sA); fB = F * np.array(sB)
    ps = lambda u, RR=R: RR * u / np.sqrt(RR * RR + u * u)

    def E(zz):
        e = 0.0
        for o, f in ((0, fA), (6, fB)):
            x = zz[o:o + 4]; p0 = zz[o + 4]; p1 = zz[o + 5]
            e += np.sum(0.25 * lam * (x ** 2 - r0 ** 2) ** 2 - f * x) + 0.25 * lam * (p0 ** 2 - r0 ** 2) ** 2
            e += 0.5 * c2w / 4 * np.sum((ps(p0) - ps(x)) ** 2)
            m = 0.25 * np.sum(EPSC * ps(x))
            e += 0.5 * c2w * (p1 - m) ** 2 + 0.5 * alpha1 * p1 ** 2          # reading U, dynamical Slot-1
        e += 0.5 * c2w * wc * (ps(zz[4], R / 2) - ps(zz[10], R / 2)) ** 2   # coarse Slot-0 link (common radius)
        e += 0.5 * c2w * wc * (zz[5] - zz[11]) ** 2                         # coarse Slot-1 link (mechanism 2)
        return e
    return E


def num_grad(E, z, h=1e-7):
    return np.array([(E(z + h * e) - E(z - h * e)) / (2 * h) for e in np.eye(len(z))])


def num_hess(E, z, h=1e-5):
    n = len(z); H = np.zeros((n, n))
    for i in range(n):
        e = np.zeros(n); e[i] = h
        H[:, i] = (num_grad(E, z + e) - num_grad(E, z - e)) / (2 * h)
    return 0.5 * (H + H.T)


for alpha1 in (0.0, 1.0):
    worst = (0.0, None, None)
    for lam, c2w, wc, R in itertools.product([1.0, 4.0], [2.0, 8.0], [2.0, 10.0], [1.0, 3.0]):
        for sA in itertools.product([1.0, -1.0], repeat=3):
            sA = (1.0,) + sA
            for _ in range(2):
                sB = tuple(rng.choice([1.0, -1.0], 4))
                E = make_E(lam, 1.0, c2w, wc, R, sA, sB, 1.0, alpha1)
                rb = rbound(lam, 1.0, 1.0)
                for start in range(3):
                    z0 = np.concatenate([rb * np.array(sA), [0.5, 0.0], rb * np.array(sB), [0.5, 0.0]])
                    z0 = z0 + 0.3 * start * rng.standard_normal(12)
                    res = minimize(E, z0, method="BFGS", options={"gtol": 1e-12})
                    xs = np.concatenate([res.x[:4], res.x[6:10], res.x[4:5], res.x[10:11]])
                    ratio = np.max(np.abs(xs)) / rb
                    if ratio > worst[0]:
                        worst = (ratio, (lam, c2w, wc, R, sA, sB), (E, res.x.copy()))
    ratio, par, (E, z) = worst
    # polish the worst equilibrium with Newton steps on the numerical gradient
    for _ in range(8):
        g = num_grad(E, z); H = num_hess(E, z)
        try:
            z = z - np.linalg.solve(H, g)
        except np.linalg.LinAlgError:
            break
    g = num_grad(E, z); H = num_hess(E, z)
    rb = rbound(par[0], 1.0, 1.0)
    xs = np.concatenate([z[:4], z[6:10], z[4:5], z[10:11]])
    r1 = [abs(z[5] - 0.25 * np.sum(EPSC * (par[3] * z[o:o + 4] / np.sqrt(par[3] ** 2 + z[o:o + 4] ** 2))))
          for o in (0, 6)]
    print(f"alpha_1 = {alpha1}: max over scan of max|phi|/r_bound = {ratio:.6f} at (lam, c2w, wc, R) = {par[:4]};"
          f" after Newton polish ratio = {np.max(np.abs(xs)) / rb:.6f}, |grad| = {np.linalg.norm(g):.1e},"
          f" min Hessian eig = {np.min(np.linalg.eigvalsh(H)):+.4f}, Slot-1 residuals |r_A| = {r1[0]:.4f}")


print("\n=== Part C: Gibbs normalisability of a free Slot-1 variable (lambda_1 = alpha_1 = 0) ===")
beta, kappa, R = 1.0, 1.0, 1.0
psi_r = lambda t: R * t / np.sqrt(R * R + t * t)
for d in (1, 2):
    omega = 2.0 if d == 1 else 2.0 * np.pi            # surface measure of the unit sphere in R^d
    limit_S = omega * np.exp(-0.5 * beta * kappa * R * R) / d
    zs = []
    for L in (10.0, 100.0, 1000.0, 10000.0):         # m = 0: integrand exp(-beta kappa/2 psi_R(rho)^2) >= e^{-beta kappa R^2/2}
        f = lambda rho: omega * rho ** (d - 1) * np.exp(-0.5 * beta * kappa * psi_r(rho) ** 2)
        zs.append(quad(f, 0.0, 10.0, limit=200)[0] + (quad(f, 10.0, L, limit=500)[0] if L > 10.0 else 0.0))
    fU = lambda rho: omega * rho ** (d - 1) * np.exp(-0.5 * beta * kappa * rho ** 2)
    zU = quad(fU, 0.0, 60.0, limit=200)[0]            # the integrand is < 1e-700 beyond 60
    print(f"d={d}, reading S: Z(L)/L^d for L = 1e1, 1e2, 1e3, 1e4: "
          + ", ".join(f"{z / L ** d:.6f}" for z, L in zip(zs, (10.0, 100.0, 1000.0, 10000.0)))
          + f"  (-> omega e^(-beta kappa R^2/2)/d = {limit_S:.6f} > 0, so Z(L) grows like L^d: not normalisable)")
    print(f"d={d}, reading U: Z(inf) = {zU:.6f}  (closed form (2 pi/(beta kappa))^(d/2) = {(2 * np.pi / (beta * kappa)) ** (d / 2):.6f})")
