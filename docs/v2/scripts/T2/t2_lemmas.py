"""Chapter 2, Lemmas 2.5-2.11 (ingredients of the discrete T2+NS certificate).

 L1  sign: Q A_k = -h grad E(Q);  d/dt E(Q exp(tA))|_0 = -h ||grad E||^2
 L2  ||grad E||_F <= mu sqrt(Delta4)  (task form)  and the sharper  ||grad E||_F^2 <= (mu^2/2) Delta4 <= mu^2 s^2
 L3  Hess E <= mu Id  on all of SO(d):  d^2/dt^2 E(Q exp(t Om)) <= mu ||Om||_F^2
 L4  Hess F <= Id for F = (1/2) d_F(., I)^2 inside the cut locus
 L5  T2:  T2^T T2 - I = A^4/4;  polar(T2(A)) = exp(Delta2(A)), |psi(th)-th| <= |th|^3/6,
          ||Delta2(A)-A||_F <= ||A||_F^3/12;  delta_op(T2) <= ||A||_F^4/16;  delta_F(T2) <= ||A||_F^4/(8 sqrt2)
 L6  polar(Q M) = Q polar(M);  R_NS keeps the polar factor iff sigma in (0, sqrt3);
     R^T R - I = -(1/4) E^2 (3I - E)
 L7  polar perturbation: d_F(polar(M+E), polar(M)) <= -(||E||_F/||E||_op) ln(1 - ||E||_op/sigma_min(M))
 L8  exp is 1-Lipschitz: d_F(exp A, exp B) <= ||A - B||_F
 L9  ||skew(X^T X^{o3}) - skew(Q^T Q^{o3})||_F <= 4 max(||X||,||Q||)_op^3 ||X - Q||_F
 L10 |Delta4(Q) - Delta4(X)| <= eps4(d, ||X^T X - I||_F)
Each inequality: random sampling + adversarial optimisation; the minimal margin is printed.
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
from t2lib import (SQ2, skew, sym, Delta4, gradE, dF_I, log_orth, polar, T2, RNS, rand_skew,
                   vec2skew, eps4)

rng = np.random.default_rng(2026)
mu = 8.0


def haar(d):
    Q, R = np.linalg.qr(rng.standard_normal((d, d)))
    Q = Q * np.sign(np.diag(R))
    if np.linalg.det(Q) < 0:
        Q[:, 0] = -Q[:, 0]
    return Q


def adversarial(fun, m, restarts=8, maxiter=400):
    """minimise fun over R^m with Nelder-Mead restarts; returns best value."""
    best = np.inf
    for r in range(restarts):
        res = minimize(fun, rng.standard_normal(m), method='Nelder-Mead',
                       options={'maxiter': maxiter, 'xatol': 1e-9, 'fatol': 1e-12})
        best = min(best, res.fun)
    return best


def Qof(x, d):
    A = np.zeros((d, d))
    iu = np.triu_indices(d, 1)
    A[iu] = x
    return expm(A - A.T)


# ------------------------------------------------------------- L1 sign
print("=== L1 sign of the T2 generator ===")
worst = 0.0
for t in range(200):
    d = int(rng.integers(3, 17))
    Q = haar(d) if t % 2 else expm(0.9 * rand_skew(rng, d))
    h = 0.01
    A = h * mu * skew(Q.T @ Q ** 3)
    G = gradE(Q, mu)
    worst = max(worst, np.linalg.norm(Q @ A + h * G))
    E = lambda U: 0.25 * mu * Delta4(U)
    dt = 1e-6
    fd = (E(Q @ expm(dt * A)) - E(Q @ expm(-dt * A))) / (2 * dt)
    assert abs(fd + h * np.sum(G * G)) < 1e-6 * (1 + h * np.sum(G * G)), (fd, h * np.sum(G * G))
print(f"max ||Q A + h grad E||_F over 200 samples = {worst:.2e};  FD dE/dt = -h||grad E||^2 confirmed")

# ------------------------------------------------------------- L2 gradient bounds
print("\n=== L2 gradient-norm bounds ===")
r_task, r_sharp, r_s = 0.0, 0.0, 0.0
for t in range(20000):
    d = int(rng.integers(2, 17))
    if t % 3 == 0:
        Q = haar(d)
    else:
        Q = expm(rng.uniform(0.01, 1.1) * rand_skew(rng, d, ['haar', 'planes', 'coord'][t % 3]))
    G2 = np.sum(gradE(Q, mu) ** 2)
    D4 = Delta4(Q)
    r_task = max(r_task, G2 / (mu ** 2 * D4 + 1e-300))
    r_sharp = max(r_sharp, G2 / (mu ** 2 * D4 / 2 + 1e-300))
    if t % 3:
        s = dF_I(Q)
        r_s = max(r_s, np.sqrt(G2) / (mu * s))
print(f"20000 samples (d=2..16, Haar + near-identity): max ||gradE||^2/(mu^2 D4) = {r_task:.6f};"
      f" max ||gradE||^2/(mu^2 D4/2) = {r_sharp:.6f}; max ||gradE||/(mu s) = {r_s:.6f}")
def Qsd(x, d):
    # Q = exp(s Om_hat), s in [0.02, 1.4] (sigmoid), Om_hat unit: avoids the roundoff regime s -> 0
    s = 0.02 + 1.38 / (1 + np.exp(-np.clip(x[-1], -50, 50)))
    return expm(s * vec2skew(x[:-1], d))


for d in [3, 4, 6, 8]:
    m = d * (d - 1) // 2
    f = lambda x: -np.sum(gradE(Qsd(x, d), mu) ** 2) / (mu ** 2 * Delta4(Qsd(x, d)) / 2)
    v = adversarial(f, m + 1, restarts=6)
    f2 = lambda x: -np.linalg.norm(gradE(Qsd(x, d), mu)) / (mu * dF_I(Qsd(x, d)))
    v2 = adversarial(f2, m + 1, restarts=6)
    print(f"  d={d}: adversarial (s in [0.02,1.4]) sup ||gradE||^2/(mu^2 D4/2) = {-v:.8f};"
          f"  sup ||gradE||/(mu s) = {-v2:.8f}")
# limit s -> 0 in extended precision (mpmath): ratio -> 1 from below on a coordinate plane
import mpmath as mp
mp.mp.dps = 50
for sval in ['1e-2', '1e-4', '1e-6']:
    ph = mp.mpf(sval) / mp.sqrt(2)
    D4 = mp.sin(2 * ph) ** 2
    G = mp.sqrt(2) / 4 * mp.sin(4 * ph)        # ||grad E||/mu on a coordinate plane
    print(f"  coordinate plane, s = {sval}: ||gradE||^2/(mu^2 D4/2) = {mp.nstr(G**2/(D4/2), 20)}")

# ------------------------------------------------------------- L3 Hess E <= mu
print("\n=== L3 Hess E <= mu Id (all of SO(d)) ===")


def d2E(Q, Om):
    # exact second derivative of E(Q exp(t Om)) at t = 0:  <D2E[Q Om], Q Om> + <grad_eucl E, Q Om^2>
    V = Q @ Om
    return -3 * mu * np.sum(Q ** 2 * V ** 2) - mu * np.sum(Q ** 3 * (Q @ Om @ Om))


worst = -np.inf
for t in range(20000):
    d = int(rng.integers(2, 17))
    Q = haar(d) if t % 2 else expm(rng.uniform(0, 1.2) * rand_skew(rng, d))
    Om = rand_skew(rng, d, ['haar', 'planes', 'coord'][t % 3])
    worst = max(worst, d2E(Q, Om) / mu)
# finite-difference sanity of d2E
Q = haar(6)
Om = rand_skew(rng, 6)
E = lambda U: 0.25 * mu * Delta4(U)
dt = 1e-4
fd = (E(Q @ expm(dt * Om)) - 2 * E(Q) + E(Q @ expm(-dt * Om))) / dt ** 2
print(f"FD check of d2E formula: {fd:.8f} vs {d2E(Q, Om):.8f}")
print(f"20000 random (Q, unit Om): max d2E/mu = {worst:.6f}  (<= 1)")
for d in [3, 4, 6]:
    m = d * (d - 1) // 2
    f = lambda x: -d2E(Qof(x[:m], d), vec2skew(x[m:], d)) / mu
    v = adversarial(f, 2 * m, restarts=6, maxiter=1500)
    print(f"  d={d}: adversarial max d2E/mu = {-v:.10f}")

# ------------------------------------------------------------- L4 Hess F <= Id
print("\n=== L4 Hess F <= Id, F = (1/2) d_F(.,I)^2 ===")


def d2F(Q, Om, dt=1e-4):
    F = lambda U: 0.5 * dF_I(U) ** 2
    return (F(Q @ expm(dt * Om)) - 2 * F(Q) + F(Q @ expm(-dt * Om))) / dt ** 2


worst = -np.inf
for t in range(3000):
    d = int(rng.integers(2, 9))
    Q = expm(rng.uniform(0.0, 3.0) * rand_skew(rng, d, ['haar', 'planes', 'coord'][t % 3]))
    if np.min(np.abs(np.angle(np.linalg.eigvals(Q)) ** 2 - np.pi ** 2)) < 0.3:
        continue                                   # stay away from the cut locus (angle pi)
    Om = rand_skew(rng, d)
    worst = max(worst, d2F(Q, Om))
print(f"3000 random (Q with rotation angles < pi, unit Om): max d2F = {worst:.6f} (<= 1 up to FD error)")
# explicit Lie formula: d2F = sum Re Psi(i lambda)|Y_lambda|^2 <= 1; check against FD at one point
Q = expm(1.7 * rand_skew(rng, 5))
Om = rand_skew(rng, 5)
X = log_orth(Q)
adX = lambda Y: X @ Y - Y @ X
# build ad_X matrix on so(5) in an orthonormal basis
iu = np.triu_indices(5, 1)
basis = []
for (i, j) in zip(*iu):
    B = np.zeros((5, 5))
    B[j, i] = 1 / SQ2
    B[i, j] = -1 / SQ2
    basis.append(B)
Mad = np.array([[np.sum(Bi * adX(Bj)) for Bj in basis] for Bi in basis])
lam, V = np.linalg.eig(Mad)
c = np.array([np.sum(B * Om) for B in basis])
# direct: Hess F(Y,Y) = <Psi(ad_X) Y, Y>, Psi(z) = z/(1-exp(-z)), evaluated by eigen-decomposition
Psi = V @ np.diag([1.0 if abs(l) < 1e-12 else l / (1 - np.exp(-l)) for l in lam]) @ np.linalg.inv(V)
lie = float(np.real(c @ Psi @ c))
print(f"Lie-formula check at a point with angles up to ~2.3 rad: <Psi(ad_X)Y,Y> = {lie:.8f}, FD = {d2F(Q, Om):.8f}")
for d in [3, 4, 5]:
    m = d * (d - 1) // 2

    def f(x):
        A = vec2skew(x[:m], d)
        sc = 2.8 * np.tanh(abs(x[2 * m]))           # rotation scale < 2.8 rad: inside cut locus for these dirs
        Qx = expm(sc * A)
        if np.max(np.abs(np.angle(np.linalg.eigvals(Qx)))) > 2.9:
            return 0.0
        return -d2F(Qx, vec2skew(x[m:2 * m], d))
    v = adversarial(f, 2 * m + 1, restarts=5, maxiter=800)
    print(f"  d={d}: adversarial max d2F = {-v:.6f}")

# ------------------------------------------------------------- L5 T2 facts
print("\n=== L5 T2(A) facts ===")
th = np.linspace(-50, 50, 2000001)
psi = np.arctan2(th, 1 - th ** 2 / 2)
r = np.abs(psi - th) / np.maximum(np.abs(th) ** 3 / 6, 1e-300)
print(f"scalar: max |psi(th)-th| / (|th|^3/6) on [-50,50] = {np.nanmax(r[np.abs(th) > 1e-3]):.6f};"
      f" psi'(th) max = {np.max((1 + th**2/2)/(1 + th**4/4)):.6f} = (1+sqrt2)/2 = {(1+SQ2)/2:.6f}")
wg, wD, w2, wF, wpol = 0, 0, 0, 0, 0
for t in range(20000):
    d = int(rng.integers(2, 17))
    A = rand_skew(rng, d, ['haar', 'planes', 'coord'][t % 3]) * rng.uniform(0.02, 1.6)
    nA = np.linalg.norm(A)
    T = T2(A)
    wg = max(wg, np.linalg.norm(T.T @ T - np.eye(d) - np.linalg.matrix_power(A, 4) / 4))
    W = polar(T)
    D2 = log_orth(W)
    wD = max(wD, np.linalg.norm(D2 - A) / (nA ** 3 / 12))
    w2 = max(w2, np.linalg.norm(T.T @ T - np.eye(d), 2) / (nA ** 4 / 16))
    wF = max(wF, np.linalg.norm(T.T @ T - np.eye(d)) / (nA ** 4 / (8 * SQ2)))
    # Delta2 commutes with A and equals f(A) with f(i th) = i psi(th)
    wpol = max(wpol, np.linalg.norm(D2 @ A - A @ D2))
print(f"20000 samples ||A||_F in [0.02,1.6]: Gram identity err {wg:.1e}; max ||D2-A||/(||A||^3/12) = {wD:.6f};"
      f" max d_op/(||A||^4/16) = {w2:.6f}; max d_F/(||A||^4/(8 sqrt2)) = {wF:.6f}; [D2,A] = {wpol:.1e}")
for d in [3, 4, 6]:
    m = d * (d - 1) // 2

    def f(x):
        A = vec2skew(x[:m], d) * (0.01 + 1.5 / (1 + np.exp(-x[m])))
        nA = np.linalg.norm(A)
        return -np.linalg.norm(log_orth(polar(T2(A))) - A) / (nA ** 3 / 12)
    v = adversarial(f, m + 1, restarts=6)
    print(f"  d={d}: adversarial max ||D2(A)-A||/(||A||^3/12) = {-v:.8f}")

# ------------------------------------------------------------- L6 polar / NS
print("\n=== L6 polar equivariance and Newton-Schulz ===")
we, wg, wk = 0, 0, 0
for t in range(5000):
    d = int(rng.integers(2, 17))
    Q = haar(d)
    M = np.eye(d) + 0.3 * rng.standard_normal((d, d)) / np.sqrt(d)
    we = max(we, np.linalg.norm(polar(Q @ M) - Q @ polar(M)))
    # NS with singular values in (0, sqrt3)
    U, S, Vt = np.linalg.svd(rng.standard_normal((d, d)))
    S = rng.uniform(0.05, np.sqrt(3) - 1e-3, d)
    Y = U @ np.diag(S) @ Vt
    Z = RNS(Y)
    wk = max(wk, np.linalg.norm(polar(Z) - polar(Y)))
    Eg = Y.T @ Y - np.eye(d)
    wg = max(wg, np.linalg.norm(Z.T @ Z - np.eye(d) + 0.25 * Eg @ Eg @ (3 * np.eye(d) - Eg)))
print(f"5000 samples: ||polar(QM)-Q polar(M)|| <= {we:.1e}; NS polar change (sigma<sqrt3) <= {wk:.1e};"
      f" NS Gram identity err <= {wg:.1e}")
Y = np.diag([1.8, 1.0, 1.0])
print(f"counterexample sigma = 1.8 > sqrt3: det polar(Y) = {np.linalg.det(polar(Y)):+.0f},"
      f" det polar(R_NS(Y)) = {np.linalg.det(polar(RNS(Y))):+.0f}  (polar factor flipped)")

# ------------------------------------------------------------- L7 polar perturbation
print("\n=== L7 polar perturbation bound ===")
worst = 0
for t in range(20000):
    d = int(rng.integers(2, 17))
    M = haar(d) @ np.diag(rng.uniform(0.5, 2.0, d)) @ haar(d)
    smin = np.linalg.svd(M, compute_uv=False)[-1]
    Ep = rng.standard_normal((d, d))
    Ep *= rng.uniform(1e-6, 0.9) * smin / np.linalg.norm(Ep, 2)
    nF, nop = np.linalg.norm(Ep), np.linalg.norm(Ep, 2)
    bound = -(nF / nop) * np.log(1 - nop / smin)
    lhs = dF_I(polar(M).T @ polar(M + Ep))
    worst = max(worst, lhs / bound)
print(f"20000 samples: max d_F(polar(M+E),polar(M)) / bound = {worst:.6f}")

# ------------------------------------------------------------- L8 exp 1-Lipschitz
print("\n=== L8 exp is 1-Lipschitz ===")
worst = 0
for t in range(20000):
    d = int(rng.integers(2, 13))
    A = rand_skew(rng, d) * rng.uniform(0, 2.0)
    B = A + rand_skew(rng, d) * rng.uniform(1e-4, 1.0)
    D = expm(A).T @ expm(B)
    if np.max(np.abs(np.angle(np.linalg.eigvals(D)))) > 3.0:
        continue
    worst = max(worst, dF_I(D) / np.linalg.norm(A - B))
for d in [3, 4]:
    m = d * (d - 1) // 2

    def f(x):
        A = vec2skew(x[:m], d) * 2.0 * np.tanh(abs(x[2 * m]))
        B = A + vec2skew(x[m:2 * m], d) * 0.8 * np.tanh(abs(x[2 * m + 1]) + 1e-3)
        D = expm(A).T @ expm(B)
        if np.max(np.abs(np.angle(np.linalg.eigvals(D)))) > 3.0:
            return 0.0
        return -dF_I(D) / np.linalg.norm(A - B)
    worst = max(worst, -adversarial(f, 2 * m + 2, restarts=6, maxiter=800))
print(f"random + adversarial: max d_F(exp A, exp B)/||A-B||_F = {worst:.8f} (<= 1)")

# ------------------------------------------------------------- L9 Lipschitz of the generator map
print("\n=== L9 generator Lipschitz bound ===")
worst = 0
for t in range(20000):
    d = int(rng.integers(2, 17))
    Q = haar(d) if t % 2 else expm(rand_skew(rng, d))
    S = sym(rng.standard_normal((d, d)))
    S *= rng.uniform(1e-7, 0.05) / np.linalg.norm(S, 2)
    X = Q @ (np.eye(d) + S)
    lhs = np.linalg.norm(skew(X.T @ X ** 3) - skew(Q.T @ Q ** 3))
    Mx = max(1.0, np.linalg.norm(X, 2))
    worst = max(worst, lhs / (4 * Mx ** 3 * np.linalg.norm(X - Q)))
print(f"20000 samples: max lhs / (4 M^3 ||X-Q||_F) = {worst:.6f}")

# ------------------------------------------------------------- L10 eps4
print("\n=== L10 eps4 transfer bound ===")
worst = 0
for t in range(20000):
    d = int(rng.integers(2, 17))
    Q = haar(d) if t % 2 else expm(rand_skew(rng, d) * rng.uniform(0, 1))
    S = sym(rng.standard_normal((d, d)))
    if t % 4 == 0:
        S = np.eye(d)                               # pure scaling: the adversarial direction
    S *= rng.uniform(1e-8, 1e-3) / np.linalg.norm(S, 2) * rng.choice([-1, 1])
    X = Q @ (np.eye(d) + S)
    dp = np.linalg.norm(X.T @ X - np.eye(d))
    worst = max(worst, abs(Delta4(X) - Delta4(Q)) / eps4(d, dp))
print(f"20000 samples: max |D4(X)-D4(Q)| / eps4(d, delta_perp(X)) = {worst:.6f}")
print(f"eps4(16, 1e-5) = {eps4(16, 1e-5):.6e};  eps4(8, 1e-5) = {eps4(8, 1e-5):.6e};"
      f"  eps4(6, 1e-5) = {eps4(6, 1e-5):.6e}")
