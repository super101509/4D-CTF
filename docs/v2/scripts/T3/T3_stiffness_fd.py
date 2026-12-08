"""Chapter 3, Proposition 3.11: stiffness of the saturated mem term at an aligned equilibrium, and arithmetic of
the v2.0 constants quoted in D.3 / §7.

E(x_i, x_j, U) = (c^2 w / 2) |Psi_R(x_i) - U Psi_R(x_j)|^2,  aligned equilibrium x_i = U x_j, |x_j| = r.
claims: one-endpoint Hessian = c^2 w D Psi(x_i)^2 with eigenvalues
   k_ang = c^2 w R^2/(R^2+r^2)  (d-1 tangential directions),  k_rad = c^2 w R^6/(R^2+r^2)^3  (radial);
   Gauss-Newton is exact there (zero residual); pair Hessian eigenvalues {0 (x d), 2 k_ang (x d-1), 2 k_rad};
   angle stiffness d^2E/dtheta^2 = k_ang r^2;  U-side: Hess_U E[UA,UA] = c^2 w |A Psi(x_j)|^2 <= c^2 w |Psi|^2 |A|_F^2/2.
Run: OMP_NUM_THREADS=1 python3 -I T3_stiffness_fd.py
"""
import os
import sys
sys.dont_write_bytecode = True                     # importing T3lib must not write __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from T3lib import psi, dpsi, skew, rand_SO, expm_skew, s_minus, EPS_PROV, SQ2

rng = np.random.default_rng(11)


def E1(xi, xj, U, R, k):
    e = psi(xi, R) - U @ psi(xj, R)
    return 0.5 * k * e @ e


def fd_hess(f, x, h):
    n = len(x)
    Hm = np.zeros((n, n))
    for a in range(n):
        for b in range(a, n):
            ea = np.zeros(n); ea[a] = h
            eb = np.zeros(n); eb[b] = h
            v = (f(x + ea + eb) - f(x + ea - eb) - f(x - ea + eb) + f(x - ea - eb)) / (4 * h * h)
            Hm[a, b] = Hm[b, a] = v
    return Hm


print("=== Part A: one-endpoint and pair Hessians at aligned equilibria vs closed forms ===")
worst = 0.0; worst_pair = 0.0; worst_gn_off = 0.0; worst_ang = 0.0; worst_U = 0.0
c2 = 1.0
for d in (3, 4, 8):
    for z in range(0, 5):
        for R0 in (1.0, 2.0):
            for r in (0.1, 0.5, 1.0, 2.0, 5.0):
                w = 0.1 * 4.0 ** z; R = R0 * 2.0 ** (-z); k = c2 * w
                U = rand_SO(d, rng)
                e = rng.standard_normal(d); e /= np.linalg.norm(e)
                xj = r * e; xi = U @ xj
                h = 1e-4 * max(r, R)
                Hfd = fd_hess(lambda x: E1(x, xj, U, R, k), xi, h)
                ev = np.sort(np.linalg.eigvalsh(Hfd))
                kang = k * R ** 2 / (R ** 2 + r ** 2)
                krad = k * R ** 6 / (R ** 2 + r ** 2) ** 3
                pred = np.sort(np.array([kang] * (d - 1) + [krad]))
                worst = max(worst, np.max(np.abs(ev - pred)) / kang)
                # Gauss-Newton J^T J (exact at zero residual)
                D = dpsi(xi, R)
                worst_gn_off = max(worst_gn_off, np.max(np.abs(k * D @ D - Hfd)) / kang)
                # pair Hessian
                if d <= 4 and z <= 2:
                    def Ep(v):
                        return E1(v[:d], v[d:], U, R, k)
                    Hp = fd_hess(Ep, np.concatenate([xi, xj]), h)
                    evp = np.sort(np.linalg.eigvalsh(Hp))
                    predp = np.sort(np.array([0.0] * d + [2 * kang] * (d - 1) + [2 * krad]))
                    worst_pair = max(worst_pair, np.max(np.abs(evp - predp)) / kang)
                # angle stiffness: x_i(theta) = U (r cos th e + r sin th f)
                f = rng.standard_normal(d); f -= (f @ e) * e; f /= np.linalg.norm(f)
                th = 1e-4
                g = lambda t: E1(U @ (r * np.cos(t) * e + r * np.sin(t) * f), xj, U, R, k)
                d2 = (g(th) - 2 * g(0.0) + g(-th)) / th ** 2
                worst_ang = max(worst_ang, abs(d2 - kang * r * r) / (kang * r * r))
                # U-side Hessian along U e^{tA}
                A = skew(rng.standard_normal((d, d))); A /= np.linalg.norm(A)
                gu = lambda t: E1(xi, xj, U @ expm_skew(t * A), R, k)
                tt = 1e-4
                d2u = (gu(tt) - 2 * gu(0.0) + gu(-tt)) / tt ** 2
                pu = k * np.sum((A @ psi(xj, R)) ** 2)
                worst_U = max(worst_U, abs(d2u - pu) / max(pu, 1e-12 * k * R * R))
print(f"max |eig(FD one-endpoint Hessian) - closed form| / k_ang over 150 cases: {worst:.3e}")
print(f"max |FD Hessian - Gauss-Newton c^2 w DPsi^2| / k_ang (aligned): {worst_gn_off:.3e}")
print(f"max |eig(FD pair Hessian) - {{0, 2k_ang, 2k_rad}}| / k_ang: {worst_pair:.3e}")
print(f"max relative error of the angle stiffness k_ang r^2: {worst_ang:.3e}")
print(f"max relative error of the U-side Hessian c^2 w |A Psi|^2: {worst_U:.3e}")
# Gauss-Newton is NOT exact off equilibrium
d = 4; R = 1.0; k = 1.0; U = rand_SO(d, rng)
xj = rng.standard_normal(d) * 2; xi = U @ xj + rng.standard_normal(d)
Hfd = fd_hess(lambda x: E1(x, xj, U, R, k), xi, 1e-4)
D = dpsi(xi, R)
print(f"off-equilibrium example: |FD Hessian - GN| / |GN| = {np.linalg.norm(Hfd - k * D @ D) / np.linalg.norm(k * D @ D):.3f} (nonzero)")

print("\n=== Part B: level scaling, w(z)=4^z w0, R_z=2^-z R0 (per c^2; w0=0.1, R0=1) ===")
w0, R0 = 0.1, 1.0
for r in (0.1, 1.0):
    print(f"r = |phi| = {r}")
    for z in range(0, 7):
        w = w0 * 4.0 ** z; R = R0 * 2.0 ** (-z)
        kang = w * R * R / (R * R + r * r)
        krad = w * R ** 6 / (R * R + r * r) ** 3
        kang_o = w0 * R0 ** 2 / (4.0 ** (-z) * R0 ** 2 + r * r)
        krad_o = 16.0 ** (-z) * w0 * R0 ** 6 / (4.0 ** (-z) * R0 ** 2 + r * r) ** 3
        m = 4.0 ** z
        print(f"  z={z}: k_ang={kang:.6e} (outline form {kang_o:.6e}, limit w0R0^2/r^2={w0 * R0 ** 2 / r ** 2:.4e})"
              f"  k_rad={krad:.6e} (outline form {krad_o:.6e}, 16^-z w0R0^6/r^6={16.0 ** (-z) * w0 * R0 ** 6 / r ** 6:.4e})"
              f"  unsaturated 4^z w0={w:.4e}  omega_ang=sqrt(k_ang/m)={np.sqrt(kang / m):.4e}  omega_rad={np.sqrt(krad / m):.4e}")

print("\n=== Part C: arithmetic of v2.0 numbers (D.3, §7, IF5) ===")
print(f"eps_prov = {EPS_PROV:.8f}; s_-(0.0125) = {s_minus(0.0125):.8f}; pi/sqrt2 = {np.pi / SQ2:.6f}")
print(f"eps_prov / 0.0125 = {EPS_PROV / 0.0125:.4f};  eps_prov / 0.0166 = {EPS_PROV / 0.0166:.4f};"
      f"  eps_prov / 14.83 = {EPS_PROV / 14.83:.6f};  eps_prov / 29.49 = {EPS_PROV / 29.49:.6f}")
print(f"0.5 / 0.0166 = {0.5 / 0.0166:.4f};  0.5/14.83 = {0.5 / 14.83:.6f}")
for (lam, r0, F) in ((1.0, 1.0, 1.0), (1.0, 1.0, 0.1), (4.0, 1.0, 1.0)):
    rts = np.roots([lam, 0, -lam * r0 ** 2, -F]); rb = float(max(rts[np.abs(rts.imag) < 1e-9].real))
    print(f"lambda={lam}, r0={r0}, F_max={F}: r_bound={rb:.6f}; linear region r_bound <= R_z holds for z <= log2(R0/r_bound) ="
          f" {np.log2(1.0 / rb):.3f} (R0=1), {np.log2(8.0 / rb):.3f} (R0=8), {np.log2(64.0 / rb):.3f} (R0=64)")
for Z in (3, 5, 8, 10):
    rb = 1.0
    R0need = 2.0 ** Z * rb
    print(f"apex level Z={Z} (N=4^Z={4 ** Z}): linear region at the apex needs R0 >= 2^Z r = {R0need:g};"
          f" then eps_max = c^2 w0 R0^2/mu >= {0.1 * R0need ** 2 / 8.0:.4g} (c^2 w0 = 0.1, mu = 8)")
