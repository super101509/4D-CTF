"""Chapter 3, torque ceiling of the saturated mem coupling (Lemma 3.2, Theorem 3.3, Corollary 3.4).

E(U) = (kappa/2) |Psi_R(x) - U Psi_R(y)|^2,   grad_U E = -kappa U skew(U^T Psi(x) Psi(y)^T)
claim: ||grad_U E||_F = kappa sqrt(|a|^2|b|^2 - (a.b)^2)/sqrt2 <= kappa |Psi(x)||Psi(y)|/sqrt2 < kappa R^2/sqrt2.
Run: OMP_NUM_THREADS=1 python3 -I T3_torque_bound.py
"""
import os
import sys
sys.dont_write_bytecode = True                     # importing T3lib must not write __pycache__
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from T3lib import psi, skew, rand_SO, expm_skew, SQ2

rng = np.random.default_rng(20261207)


def energy(U, x, y, R, kappa):
    e = psi(x, R) - U @ psi(y, R)
    return 0.5 * kappa * e @ e


def grad(U, x, y, R, kappa):
    a, b = psi(x, R), psi(y, R)
    return -kappa * U @ skew(U.T @ np.outer(a, b))


print("=== Part A: skew identity and Riemannian gradient (finite differences) ===")
worst_id = 0.0
for _ in range(20000):
    d = rng.integers(2, 17)
    a = rng.standard_normal(d) * 10 ** rng.uniform(-3, 3)
    b = rng.standard_normal(d) * 10 ** rng.uniform(-3, 3)
    lhs = np.linalg.norm(skew(np.outer(a, b))) ** 2
    rhs = 0.5 * ((a @ a) * (b @ b) - (a @ b) ** 2)
    worst_id = max(worst_id, abs(lhs - rhs) / max(1e-300, (a @ a) * (b @ b)))
print(f"max relative error of ||skew(ab^T)||_F^2 = (|a|^2|b|^2-(a.b)^2)/2 over 20000 draws: {worst_id:.2e}")
worst_fd = 0.0
for _ in range(300):
    d = rng.integers(2, 9)
    R = 10 ** rng.uniform(-1, 1)
    kappa = 10 ** rng.uniform(-1, 1)
    U = rand_SO(d, rng)
    x = rng.standard_normal(d) * 10 ** rng.uniform(-1, 2)
    y = rng.standard_normal(d) * 10 ** rng.uniform(-1, 2)
    A = skew(rng.standard_normal((d, d)))
    h = 1e-5
    fd = (energy(U @ expm_skew(h * A), x, y, R, kappa) - energy(U @ expm_skew(-h * A), x, y, R, kappa)) / (2 * h)
    an = np.sum(grad(U, x, y, R, kappa) * (U @ A))
    worst_fd = max(worst_fd, abs(fd - an) / (1e-12 + abs(an) + np.linalg.norm(A) * kappa * R * R))
print(f"max relative FD error of <grad_U E, UA> (300 random cases): {worst_fd:.2e}")

print("\n=== Part B: random sampling of torque / ceiling, ceiling = kappa R^2/sqrt2 ===")
mx_ratio = 0.0
mx_bound_viol = -np.inf
for _ in range(100000):
    d = rng.integers(2, 17)
    R = 10 ** rng.uniform(-2, 1)
    kappa = 1.0
    U = rand_SO(d, rng) if d <= 8 else np.linalg.qr(rng.standard_normal((d, d)))[0]
    amp = 10 ** rng.uniform(-3, 6)
    x = rng.standard_normal(d) * amp
    y = rng.standard_normal(d) * amp * 10 ** rng.uniform(-1, 1)
    a, b = psi(x, R), psi(y, R)
    t = np.linalg.norm(skew(U.T @ np.outer(a, b)))
    mx_bound_viol = max(mx_bound_viol, t - np.linalg.norm(a) * np.linalg.norm(b) / SQ2)
    mx_ratio = max(mx_ratio, t / (R * R / SQ2))
print(f"100000 draws (d=2..16, |phi| up to 1e6 x R): max torque/ceiling = {mx_ratio:.12f}, 1 - max = {1 - mx_ratio:.3e},"
      f" max [torque - |Psi_i||Psi_j|/sqrt2] = {mx_bound_viol:.2e}")

print("\n=== Part C: adversarial maximisation of torque/ceiling (L-BFGS over x, y, U = exp(A)) ===")
for d in (2, 3, 4, 8):
    best = 0.0
    bestamp = None
    for trial in range(20):
        R = 1.0
        nA = d * (d - 1) // 2
        iu = np.triu_indices(d, 1)

        def unpack(p):
            x, y = p[:d], p[d:2 * d]
            A = np.zeros((d, d)); A[iu] = p[2 * d:]
            A = A - A.T
            return x, y, expm_skew(A)

        def neg(p):
            x, y, U = unpack(p)
            a, b = psi(x, R), psi(y, R)
            return -np.linalg.norm(skew(U.T @ np.outer(a, b))) / (R * R / SQ2)
        p0 = np.concatenate([rng.standard_normal(2 * d) * 3, rng.standard_normal(nA)])
        res = minimize(neg, p0, method="L-BFGS-B", options={"maxiter": 5000, "ftol": 1e-15, "gtol": 1e-12})
        if -res.fun > best:
            best = -res.fun
            x, y, U = unpack(res.x)
            bestamp = (np.linalg.norm(x), np.linalg.norm(y))
    print(f"d={d}: best ratio found {best:.9f} (<1) at |x|={bestamp[0]:.3g}, |y|={bestamp[1]:.3g}")
print("explicit maximising family x = t e1, y = t e2, U = I: ratio = t^2/(R^2+t^2):")
for t in (1, 10, 100, 1e4):
    x = np.array([t, 0.0]); y = np.array([0.0, t])
    a, b = psi(x, 1.0), psi(y, 1.0)
    r = np.linalg.norm(skew(np.outer(a, b))) / (1 / SQ2)
    print(f"   t={t:g}: ratio={r:.10f}, t^2/(1+t^2)={t * t / (1 + t * t):.10f}")

print("\n=== Part D: ceilings per level (c^2=1, w0=0.1, R0=1, mu=8; outline calibration 0.0125) ===")
c2, w0, wp0, R0, mu = 1.0, 0.1, 0.1, 1.0, 8.0
for z in range(0, 7):
    w = 4.0 ** z * w0
    Rz = 2.0 ** (-z) * R0
    eps_h = c2 * w * Rz ** 2 / mu
    outline = c2 * (4 ** z * w0) * (2.0 ** (-z) * R0) ** 2 / mu
    zc, zP = z, z + 1
    eps_v = c2 * (4.0 ** zP * wp0 / 4) * (2.0 ** (-zc) * R0) ** 2 / mu
    eps_v_alt = c2 * (4.0 ** zc * wp0 / 4) * (2.0 ** (-zc) * R0) ** 2 / mu
    eps_v_RP = c2 * (4.0 ** zP * wp0 / 4) * (2.0 ** (-zP) * R0) ** 2 / mu
    print(f"z={z}: horizontal eps_max={eps_h:.6f} (outline formula {outline:.6f});"
          f" vertical slot-0 (w_perp(z_P)/4, R_zc) {eps_v:.6f}; with w_perp(z_c)/4: {eps_v_alt:.6f};"
          f" with R_zP on both: {eps_v_RP:.6f}")

print("\n=== Part E: Slot-1 links WITHOUT 5A ===")
# reading S: parent slot-1 saturated, residual r = Psi(yP) - (1/4) sum_c eps_c U_c Psi(x_c); torque on U_c:
# (c^2 w_perp/4) ||skew(U_c^T r Psi_c^T)||; normalise by the slot-0 ceiling (c^2 w_perp/4) R^2/sqrt2.
epsc = np.array([1.0, -1.0, 1.0, -1.0])


def slot1_ratio(p, d, R, readS=True):
    yP = p[:d]
    xs = p[d:5 * d].reshape(4, d)
    nA = d * (d - 1) // 2
    iu = np.triu_indices(d, 1)
    Us = []
    for c in range(4):
        A = np.zeros((d, d)); A[iu] = p[5 * d + c * nA:5 * d + (c + 1) * nA]
        Us.append(expm_skew(A - A.T))
    Ps = psi(xs, R)
    m = 0.25 * sum(epsc[c] * Us[c] @ Ps[c] for c in range(4))
    r = (psi(yP, R) if readS else yP) - m
    t = np.linalg.norm(skew(Us[0].T @ np.outer(r, Ps[0])))
    return t / (R * R / SQ2)


for d in (2, 3, 4):
    best = 0.0
    nA = d * (d - 1) // 2
    for trial in range(30):
        p0 = np.concatenate([rng.standard_normal(5 * d) * 5, rng.standard_normal(4 * nA)])
        res = minimize(lambda p: -slot1_ratio(p, d, 1.0, True), p0, method="L-BFGS-B",
                       options={"maxiter": 4000, "ftol": 1e-15, "gtol": 1e-12})
        best = max(best, -res.fun)
    print(f"reading S (parent slot-1 saturated, dynamical), d={d}: sup torque/slot0-ceiling found = {best:.6f} (theory sup 7/4 = 1.75, not attained)")
for amp in (1.0, 10.0, 100.0, 1000.0):
    d = 3
    yP = np.array([0.0, amp, 0.0])
    xs = np.array([[1e6, 0, 0], [0, -1e6, 0], [0, 1e6, 0], [0, -1e6, 0]], float)
    p = np.concatenate([yP, xs.ravel(), np.zeros(4 * 3)])
    print(f"reading U (parent slot-1 unsaturated, dynamical), |y_P|={amp:g}: torque/slot0-ceiling = {slot1_ratio(p, d, 1.0, False):.4f} (unbounded, ~|y_P|/R)")

print("\n=== Part F: several heads ===")
mx_joint, mx_head = 0.0, 0.0
for _ in range(20000):
    K = rng.integers(2, 5); dm = rng.integers(2, 7)
    R = 1.0
    x = rng.standard_normal(K * dm) * 10 ** rng.uniform(-1, 4)
    y = rng.standard_normal(K * dm) * 10 ** rng.uniform(-1, 4)
    a, b = psi(x, R), psi(y, R)            # whole-vector saturation
    tot = 0.0
    for k in range(K):
        Uk = rand_SO(dm, rng)
        tk = np.linalg.norm(skew(Uk.T @ np.outer(a[k * dm:(k + 1) * dm], b[k * dm:(k + 1) * dm])))
        tot += tk
        mx_head = max(mx_head, tk / (R * R / SQ2))
    mx_joint = max(mx_joint, tot / (R * R / SQ2))
print(f"whole-vector saturation, K=2..4 heads: max per-head torque/ceiling = {mx_head:.6f}, "
      f"max SUM over heads of torque/ceiling = {mx_joint:.6f} (joint budget < 1)")
mx_ph = 0.0
for _ in range(20000):
    K = rng.integers(2, 5); dm = rng.integers(2, 7)
    x = rng.standard_normal((K, dm)) * 10 ** rng.uniform(-1, 4)
    y = rng.standard_normal((K, dm)) * 10 ** rng.uniform(-1, 4)
    a, b = psi(x, 1.0), psi(y, 1.0)        # per-head saturation
    for k in range(K):
        Uk = rand_SO(dm, rng)
        mx_ph = max(mx_ph, np.linalg.norm(skew(Uk.T @ np.outer(a[k], b[k]))) * SQ2)
print(f"per-head saturation: max per-head torque/ceiling = {mx_ph:.12f}, 1 - max = {1 - mx_ph:.3e}")

print("\n=== Part G: a link in several terms; double counting of an undirected edge ===")
d = 4; R = 1.0
U = rand_SO(d, rng)
x = rng.standard_normal(d) * 50; y = rng.standard_normal(d) * 50
G1 = grad(U, x, y, R, 1.0)
# same edge counted as (i,j) and (j,i) with U_ji = U_ij^T: second term |Psi(y) - U^T Psi(x)|^2 = |U Psi(y) - Psi(x)|^2
def e2(Um):
    return 0.5 * np.sum((psi(x, R) - Um @ psi(y, R)) ** 2) + 0.5 * np.sum((psi(y, R) - Um.T @ psi(x, R)) ** 2)
A = skew(rng.standard_normal((d, d))); h = 1e-6
fd2 = (e2(U @ expm_skew(h * A)) - e2(U @ expm_skew(-h * A))) / (2 * h)
print(f"directional derivative, single term {np.sum(G1 * (U @ A)):.10f}; both orientations {fd2:.10f}; ratio {fd2 / np.sum(G1 * (U @ A)):.8f}")
