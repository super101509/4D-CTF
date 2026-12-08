"""Chapter 3, Theorem 3.5 sharpness and Proposition 3.6 (discrete-time geodesic Euler lock).

Part A  feedback adversary on one saturated link: the matter is chosen at every instant so that the coupling
        torque has maximal norm and points radially outward; compare max d_F with s_-(eps_eff).
Part B  same adversary, unsaturated coupling with |phi| = 100: escape.
Part C  step bound h_hat_max(eps) of Proposition 3.6 and exact geodesic Euler runs at/above it.
Run: OMP_NUM_THREADS=1 python3 -I T3_adversary_discrete.py
"""
import os
import sys
sys.dont_write_bytecode = True                     # importing T3lib must not write __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize_scalar
from T3lib import (psi, skew, expm_skew, dF, grad_disc, rand_signed_perm_plus, s_minus, s_plus, Gamma,
                   S_OPT, EPS_PROV, S_CRIT, SQ2, nearest_crystal)

rng = np.random.default_rng(7)
mu, eta = 8.0, 1.0


def logm_orth(M):
    """real logarithm of a rotation close to I (no eigenvalue -1)."""
    w, V = np.linalg.eig(M)
    L = (V * np.log(w)) @ np.linalg.inv(V)
    return skew(L.real)


def adversary_matter(U, P, R, amp, J0, sat=True):
    """returns (a, b) = (Psi(phi_i), Psi(phi_j)) giving the outward torque of maximal norm on U."""
    X = logm_orth(P.T @ U)
    if np.linalg.norm(X) < 1e-14:
        X = J0
    # dominant rotation plane of X: X = sum theta (v u^T - u v^T); take the top singular pair
    uu, ss, vt = np.linalg.svd(X)
    u1, v1 = vt[0], uu[:, 0]            # X v ... ; X = sum s_k uu_k vt_k^T
    # skew(U^T a b^T) must be parallel to +X/|X| (outward); with U^T a = rho*v1, b = rho*u1 we get
    # skew(rho^2 v1 u1^T) = rho^2/2 (v1 u1^T - u1 v1^T); X ~ s (uu vt^T) restricted to the plane.
    phi_j = amp * u1
    phi_i = amp * (U @ v1)
    a, b = (psi(phi_i, R), psi(phi_j, R)) if sat else (phi_i, phi_j)
    # orient: want <skew(U^T a b^T), X> > 0
    if np.sum(skew(U.T @ np.outer(a, b)) * X) < 0:
        phi_i = -phi_i; a = -a
    return a, b


def run_adversary(d, R, kappa, amp, T=6.0, dt=1e-3, sat=True, scheme="flow"):
    P = rand_signed_perm_plus(d, rng)
    J0 = np.zeros((d, d)); J0[0, 1], J0[1, 0] = -1 / SQ2, 1 / SQ2
    U = P @ expm_skew(1e-9 * J0)
    rmax = 0.0
    for n in range(int(T / dt)):
        a, b = adversary_matter(U, P, R, amp, J0, sat)
        tau = -kappa * U @ skew(U.T @ np.outer(a, b))
        G = grad_disc(U, mu) + tau
        U = U @ expm_skew(-eta * dt * (U.T @ G))
        if n % 10 == 0:
            r = dF(P[None], U[None])[0]
            rmax = max(rmax, r)
    r_end = dF(P[None], U[None])[0]
    changed = not np.allclose(nearest_crystal(U), P)
    return rmax, r_end, changed


print("=== Part A: feedback adversary, saturated coupling (c^2 w = kappa, eps_eff = kappa |Psi|^2 / mu) ===")
for d in (3, 4, 8):
    for kappa, R in ((0.1, 1.0), (0.4, 0.5), (1.6, 0.25)):       # z = 0, 1, 2 with w(z)=4^z*0.1, R_z = 2^-z
        for amp in (1e2, 1e4):
            rho2 = (R * amp / np.sqrt(R * R + amp * amp)) ** 2
            eps_eff = kappa * rho2 / mu
            rmax, r_end, ch = run_adversary(d, R, kappa, amp)
            s_cp = SQ2 * np.arcsin(2 * eps_eff) / 4
            print(f"d={d} kappa={kappa} R={R} |phi|={amp:g}: eps_eff={eps_eff:.8f}  max_t d_F={rmax:.8f}"
                  f"  s_-(eps_eff)={s_minus(eps_eff):.8f}  coordinate-plane equilibrium {s_cp:.8f}"
                  f"  s_-(eps_max=0.0125)={s_minus(0.0125):.8f}  pointer changed: {ch}")

print("\n=== Part B: feedback adversary, UNsaturated coupling ===")
for d in (3, 4, 8):
    for kappa in (0.1, 0.4):
        for amp in (1.0, 3.0, 100.0):
            eps_eff = kappa * amp ** 2 / mu
            rmax, r_end, ch = run_adversary(d, 1.0, kappa, amp, sat=False, T=6.0, dt=2e-4 if amp > 10 else 1e-3)
            print(f"d={d} kappa={kappa} |phi|={amp:g}: eps_eff={eps_eff:.4g}  max_t d_F={rmax:.5f}  final d_F={r_end:.5f}"
                  f"  pointer changed: {ch}")

print("\n=== Part C: discrete-time geodesic Euler (Proposition 3.6) ===")


def hmax(eps, s=S_OPT):
    sm = s_minus(eps)

    def neg(s1):
        delta = Gamma(s1) - eps
        f1 = SQ2 * s1 * delta / (s + eps / SQ2) ** 2
        f2 = (s - s1) / (s1 + eps / SQ2)
        return -min(f1, f2)
    res = minimize_scalar(neg, bounds=(sm + 1e-9, s - 1e-9), method="bounded", options={"xatol": 1e-12})
    return -res.fun, res.x


for eps in (0.0125, 0.05, 0.2, 0.3, 0.4, 0.45, 0.48):
    hm, s1 = hmax(eps)
    print(f"eps={eps}: h_hat_max = eta*dt*mu <= {hm:.6f} (optimal s1 = {s1:.6f}, s_-(eps) = {s_minus(eps):.6f})")


def run_discrete(d, eps, hhat, K=3000, start=S_OPT):
    """worst-case: torque of norm exactly eps*mu/sqrt2 pointing radially outward, start on the sphere r = start."""
    P = rand_signed_perm_plus(d, rng)
    # random multi-plane start direction
    A = skew(rng.standard_normal((d, d))); A /= np.linalg.norm(A)
    U = P @ expm_skew(start * A)
    h = hhat / mu
    rmax = dF(P[None], U[None])[0]
    for k in range(K):
        X = logm_orth(P.T @ U)
        r = np.linalg.norm(X)
        Om = X / r if r > 1e-15 else A
        tau = -(eps * mu / SQ2) * U @ Om               # -tau points outward
        G = grad_disc(U, mu) + tau
        U = U @ expm_skew(-h * (U.T @ G))
        rmax = max(rmax, dF(P[None], U[None])[0])
    return rmax, dF(P[None], U[None])[0], not np.allclose(nearest_crystal(U), P)


for eps in (0.0125, 0.3, 0.45):
    hm, _ = hmax(eps)
    for mult in (1.0, 2.0, 3.0, 4.0):
        worst = 0.0; anych = False; fin = []
        for trial in range(6):
            d = (3, 4, 8)[trial % 3]
            rm, re, ch = run_discrete(d, eps, mult * hm, K=1500)
            worst = max(worst, rm); anych |= ch; fin.append(re)
        print(f"eps={eps} h_hat={mult * hm:.4f} ({mult:g} x bound): max_k d_F - s_opt = {worst - S_OPT:+.3e},"
              f" final d_F range [{min(fin):.5f}, {max(fin):.5f}] (s_-={s_minus(eps):.5f}), pointer changed: {anych}")
