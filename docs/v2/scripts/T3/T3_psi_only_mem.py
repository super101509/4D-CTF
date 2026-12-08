"""Chapter 3, Propositions 3.13-3.15: why Psi_R must stay out of comp, sig and the hippocampal bus Phi_MH.

Part A  comp: Hessian of the saturated connection energy at a flat configuration = L (x) c^2 w DPsi^2:
        condition number multiplied by (1 + r^2/R^2)^2; radial non-convexity d^2/dx^2 (1/2)psi(x)^2 < 0 for |x| > R/sqrt3.
Part B  sig: two-tone drive of a saturated chain vs the linear chain: third-order intermodulation (IMD3) products.
Part C  Phi_MH: query saturation = positive rescaling: argmax unchanged, soft retrieval (posterior / reconstruction)
        degraded; logit gaps capped by 2 beta R |k|max (query only) or 2 beta R^2 (keys and query saturated).
Run: OMP_NUM_THREADS=1 python3 -I T3_psi_only_mem.py
"""
import os
import sys
sys.dont_write_bytecode = True                     # importing T3lib must not write __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from T3lib import psi, dpsi

rng = np.random.default_rng(13)

print("=== Part A: comp conditioning and convexity ===")
n = 4; d = 3; kap = 1.0
idx = np.arange(n * n).reshape(n, n)
edges = [(idx[a, b], idx[a + 1, b]) for a in range(n - 1) for b in range(n)] + \
        [(idx[a, b], idx[a, b + 1]) for a in range(n) for b in range(n - 1)]
Lg = np.zeros((n * n, n * n))
for i, j in edges:
    Lg[i, i] += 1; Lg[j, j] += 1; Lg[i, j] -= 1; Lg[j, i] -= 1
evL = np.sort(np.linalg.eigvalsh(Lg))
condL = evL[-1] / evL[1]
e = np.array([1.0, 0.0, 0.0])


def hess_total(r, R, sat):
    """FD-free exact Hessian of sum_e kap/2 |Psi(x_i) - Psi(x_j)|^2 at the flat configuration x_i = r e (U = I)."""
    D = dpsi(r * e, R) if sat else np.eye(d)
    return np.kron(Lg, kap * D @ D)


print(f"graph Laplacian of the 4x4 open grid: cond (nonzero part) = {condL:.4f}")
for R in (1.0,):
    for r in (0.0, 0.5, 1.0, 2.0, 4.0):
        H = hess_total(r, R, True)
        ev = np.sort(np.linalg.eigvalsh(H))
        nz = ev[ev > 1e-12 * ev[-1]]
        print(f"   saturated, r/R={r / R:4.1f}: cond(Hess, nonzero part) = {nz[-1] / nz[0]:12.4f};"
              f" predicted cond(L)(1+r^2/R^2)^2 = {condL * (1 + r * r / (R * R)) ** 2:12.4f}; linear: {condL:.4f}")
# FD check of the exact Hessian at one amplitude
r, R = 2.0, 1.0
X0 = np.tile(r * e, (n * n, 1)) + 0.0


def Etot(v):
    X = v.reshape(n * n, d)
    P = psi(X, R)
    return sum(0.5 * kap * np.sum((P[i] - P[j]) ** 2) for i, j in edges)


h = 1e-4; v0 = X0.ravel(); m = len(v0)
Hfd = np.zeros((m, m))
for a in range(m):
    ea = np.zeros(m); ea[a] = h
    for b in range(a, m):
        eb = np.zeros(m); eb[b] = h
        Hfd[a, b] = Hfd[b, a] = (Etot(v0 + ea + eb) - Etot(v0 + ea - eb) - Etot(v0 - ea + eb) + Etot(v0 - ea - eb)) / (4 * h * h)
print(f"   FD check of the Kronecker Hessian at r/R=2: max abs error = {np.max(np.abs(Hfd - hess_total(r, R, True))):.2e}")
# radial non-convexity: f(x) = 1/2 psi(x)^2 (one endpoint pinned at 0), closed form R^4 (R^2 - 3x^2)/(R^2+x^2)^3
R = 1.0
xs = np.linspace(0, 5, 2001)
ps = lambda x: R * x / np.sqrt(R * R + x * x)
hh = 1e-4
fpp = (0.5 * ps(xs + hh) ** 2 - ps(xs) ** 2 + 0.5 * ps(xs - hh) ** 2) / hh ** 2
cf = R ** 4 * (R * R - 3 * xs ** 2) / (R * R + xs ** 2) ** 3
print(f"   d^2/dx^2 (1/2)psi_R(x)^2: max |FD - R^4(R^2-3x^2)/(R^2+x^2)^3| = {np.max(np.abs(fpp - cf)):.2e};"
      f" min value {cf.min():.6f} at x = {xs[np.argmin(cf)]:.4f} (closed form: minimum -1/4 at x = R);"
      f" sign change at x = R/sqrt3 = {1 / np.sqrt(3):.6f}")
# pair energy with both endpoints free in 1D: Hessian of 1/2 (psi(x)-psi(y))^2 has a negative eigenvalue
x, y = 2.0, 0.3
gx = lambda x, y: 0.5 * (ps(x) - ps(y)) ** 2
Hxy = np.zeros((2, 2)); h = 1e-4
for a, (dx1, dy1) in enumerate(((h, 0), (0, h))):
    for b, (dx2, dy2) in enumerate(((h, 0), (0, h))):
        Hxy[a, b] = (gx(x + dx1 + dx2, y + dy1 + dy2) - gx(x + dx1 - dx2, y + dy1 - dy2)
                     - gx(x - dx1 + dx2, y - dy1 + dy2) + gx(x - dx1 - dx2, y - dy1 - dy2)) / (4 * h * h)
print(f"   pair energy 1/2(psi(x)-psi(y))^2 at (x,y)=(2,0.3), R=1: Hessian eigenvalues {np.round(np.linalg.eigvalsh(Hxy), 6)}")

print("\n=== Part B: sig chain, two-tone drive at node 0, spectrum at the last node ===")


def chain(sat, a_drive, R=1.0, N=6, T=1200.0, dt=0.01, gamma=0.3):
    """scalar chain m=1, coupling k=1 through psi_R (or identity), damping gamma; two tones on FFT bins."""
    Trec = T / 2
    w1, w2 = 2 * np.pi * 96 / Trec, 2 * np.pi * 108 / Trec          # IMD3 2w1-w2 on bin 84, 2w2-w1 on bin 120
    x = np.zeros(N); v = np.zeros(N); out = []
    k = 1.0
    nst = int(round(T / dt))
    for s_ in range(nst):
        t = s_ * dt
        P = R * x / np.sqrt(R * R + x * x) if sat else x
        D = (R ** 3 / (R * R + x * x) ** 1.5) if sat else np.ones(N)
        res = P[:-1] - P[1:]
        g = np.zeros(N)
        g[:-1] += k * D[:-1] * res
        g[1:] -= k * D[1:] * res
        f = -g - gamma * v
        f[0] += a_drive * (np.cos(w1 * t) + np.cos(w2 * t))
        v += dt * f; x += dt * v
        if s_ >= nst // 2:
            out.append(x[-1])
    out = np.array(out)
    sp = np.abs(np.fft.rfft(out)) * 2 / len(out)
    return sp[96], sp[108], sp[84], sp[120], np.max(np.abs(out))


for a in (0.002, 0.01, 0.05):
    lin = chain(False, a)
    sat = chain(True, a)
    print(f"drive {a}: output amplitude (tone 1) linear {lin[0]:.4e}, saturated {sat[0]:.4e};"
          f" IMD3/fundamental linear = {lin[2] / lin[0]:.2e}, saturated (R=1) = {sat[2] / sat[0]:.2e};"
          f" (saturated IMD3/fund) / (A_out/R)^2 = {sat[2] / sat[0] / sat[0] ** 2:.3f}")
# static map check: psi(s) = s - s^3/(2R^2) + ... => IMD3 amplitude of psi applied to a1 cos + a2 cos ~ (3/8) a1^2 a2 / R^2
for a1 in (0.01, 0.05, 0.1):
    t = np.linspace(0, 2 * np.pi * 100, 2 ** 18, endpoint=False)
    w1, w2 = 7.0, 8.0
    s = a1 * (np.cos(w1 * t) + np.cos(w2 * t))
    ysat = s / np.sqrt(1 + s * s)
    sp = np.abs(np.fft.rfft(ysat)) * 2 / len(t)
    fr = np.fft.rfftfreq(len(t), t[1] - t[0]) * 2 * np.pi
    im3 = sp[np.argmin(np.abs(fr - (2 * w1 - w2)))]
    print(f"static map, a1=a2={a1}: IMD3 amplitude {im3:.4e}  vs (3/8) a^3 = {3 / 8 * a1 ** 3:.4e}")

print("\n=== Part C: hippocampal retrieval with and without query saturation ===")
M, d = 100, 16
K = rng.standard_normal((M, d)); K /= np.linalg.norm(K, axis=1, keepdims=True)
Vv = rng.standard_normal((M, d)); Vv /= np.linalg.norm(Vv, axis=1, keepdims=True)
for beta in (12.0, 20.0):
    for R in (np.inf, 2.0, 1.0, 0.5, 0.25, 0.125):
        acc = []; pst = []; rec = []; bound_ok = True
        for mu_ in range(M):
            for rep in range(5):
                q = K[mu_] + 0.05 * rng.standard_normal(d)
                qs = q if np.isinf(R) else psi(q, R)
                s = beta * K @ qs
                p = np.exp(s - s.max()); p /= p.sum()
                acc.append(np.argmax(s) == mu_)
                pst.append(p[mu_])
                rec.append(np.linalg.norm(p @ Vv - Vv[mu_]))
                if not np.isinf(R):
                    ub = 1.0 / (1.0 + (M - 1) * np.exp(-2 * beta * R * 1.0))
                    bound_ok &= p[mu_] <= ub + 1e-12
        tag = "none" if np.isinf(R) else f"{R:g}"
        print(f"beta={beta:g}, query saturation R={tag:>5s}: argmax Top-1 = {np.mean(acc):.4f}, mean posterior p* = {np.mean(pst):.6f},"
              f" mean reconstruction error = {np.mean(rec):.3e}, bound p* <= 1/(1+(M-1)e^(-2 beta R)) holds: {bound_ok}")
# both keys and queries saturated: logit range < 2 beta R^2, independent of the amplitude A
beta = 12.0
for A in (1.0, 10.0, 100.0):
    Ks = A * K
    q = A * K[0]
    gap_lin = beta * (Ks[0] @ q - np.max(np.delete(Ks @ q, 0)))
    gap_sat = beta * (psi(Ks[0], 1.0) @ psi(q, 1.0) - np.max(np.delete(psi(Ks, 1.0) @ psi(q, 1.0), 0)))
    print(f"amplitude A={A:g}: logit gap unsaturated {gap_lin:.4g} (~A^2), keys+query saturated (R=1) {gap_sat:.4f} (< 2 beta R^2 = {2 * beta:.1f})")
