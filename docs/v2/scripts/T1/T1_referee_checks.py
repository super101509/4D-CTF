"""Chapter 1, referee script: independent re-derivation of the chapter's constants and adversarial checks
written WITHOUT T1lib (own matrix exponential, own Hessian, own constants), so that errors shared by the
theorist's scripts would show up here.

  R1  constants with mpmath (40 digits): lock constants, s_-(eps), eps_uniq, s_cvx, the cos(4phi) limit,
      Delta4 thresholds, the SHARP transport constant eps4(d, delta) = sqrt d (M^3+M^2+M+1)(1 - sqrt(1-delta)),
      M = sqrt(1+delta), and what it implies for v2.0's 0.454379 / 0.493649 / IF1 (d_F < 0.4936, theta < 20 deg)
  R2  R(s;Om) - g(phi) >= 0: independent implementation (eigen-decomposition exponential, finite-difference
      validation of R), random + Nelder-Mead/L-BFGS adversarial search, d = 2..9, phi up to pi/2;
      outside the domain (phi > pi/2) the bound must fail somewhere (domain restriction is necessary)
  R3  Hessian lower bound H_lb (Prop. 1.9): exact lambda_min via an orthonormal basis of so(d), adversarial
      minimisation over the sphere d_F = sqrt2 phi; comparison with cos(4 phi); step-wise exact maxima over A
  R4  transport lemma with the sharp eta(delta) = 1 - sqrt(1 - delta): random and extremal X = (1 +- e) P;
      the tempting first-order reading eta = delta/2 with M = max|X_ab| fails at X = (1 - e) P (ratio 1/(1 - e/2))
  R5  entry lemma near its sharp boundary: Q = R45 exp(small) and random Q with Delta4 just below 1
  R6  chordal decoding radius (Theorem 1.16(e)): 2(1 - M_bb) <= d - tr M on SO(d); column argmax = P whenever
      ||Q - P||_F < sqrt(4 - 2 sqrt2) = 1.0824 (random + adversarial); tightness at the 45-degree rotation
  R7  direct column-argmax decoding of an off-manifold X with the sharp threshold ||X^T X - I||_F < 0.02809
Run: OMP_NUM_THREADS=1 python3 -I T1_referee_checks.py      (about 2-3 minutes; writes only to stdout)
"""
import os
import sys
import time

sys.dont_write_bytecode = True
import numpy as np
import mpmath as mp
from scipy.optimize import minimize, linear_sum_assignment

mp.mp.dps = 40
t0 = time.time()
rng = np.random.default_rng(20261208)
SQ2 = np.sqrt(2.0)


# ---------------------------------------------------------------- R1: constants
def kf(x):
    return mp.cos(x) ** 3 * mp.sin(x) - x * mp.sin(x) ** 2


def dkf(x):
    return mp.diff(kf, x)


def Gam_mp(s):
    return 2 * kf(s / mp.sqrt(2))


def Hlb_mp(p):
    return mp.cos(p) - mp.mpf(3) / 2 * mp.sin(2 * p) ** 2 - p * mp.sqrt((9 * (1 - mp.cos(p)) + 2 * mp.sin(p) ** 4) / 2)


print("=== R1. constants (mpmath, 40 digits) ===")
phi_opt = mp.findroot(dkf, 0.3775)
phi_crit = mp.findroot(kf, 0.6985)
s_opt = mp.sqrt(2) * phi_opt
eps_prov = 2 * kf(phi_opt)
s_crit = mp.sqrt(2) * phi_crit
print(f"  phi_opt  = {mp.nstr(phi_opt, 20)} rad = {mp.nstr(phi_opt * 180 / mp.pi, 15)} deg")
print(f"  s_opt    = {mp.nstr(s_opt, 15)}   eps_prov = {mp.nstr(eps_prov, 15)}")
print(f"  phi_crit = {mp.nstr(phi_crit * 180 / mp.pi, 15)} deg   s_crit = {mp.nstr(s_crit, 15)}")
print(f"  chord slope s_opt/eps_prov = {mp.nstr(s_opt / eps_prov, 15)}   Gam(pi/(4sqrt2)) = {mp.nstr(Gam_mp(mp.pi / (4 * mp.sqrt(2))), 15)}")
print(f"  closed form (1+sqrt2)/4 - (2-sqrt2)pi/16 = {mp.nstr((1 + mp.sqrt(2)) / 4 - (2 - mp.sqrt(2)) * mp.pi / 16, 15)}")


def s_minus(e):
    return mp.findroot(lambda s: Gam_mp(s) - e, (mp.mpf('1e-30'), s_opt), solver='anderson')


def s_plus(e):
    return mp.findroot(lambda s: Gam_mp(s) - e, (s_opt, s_crit), solver='anderson')


for e in ['0.0125', '0.3', '0.45', '0.48', '0.489', '0.4895']:
    e = mp.mpf(e)
    print(f"  eps = {mp.nstr(e, 5):>7s}: s_- = {mp.nstr(s_minus(e), 12):>16s}  s_+ = {mp.nstr(s_plus(e), 12):>14s}"
          f"  (eps/sqrt2 = {mp.nstr(e / mp.sqrt(2), 10)}, slope*eps = {mp.nstr(e * s_opt / eps_prov, 10)})")
phi0 = mp.findroot(Hlb_mp, 0.379)
print(f"  zero of H_lb: phi_0 = {mp.nstr(phi0, 15)} rad = {mp.nstr(phi0 * 180 / mp.pi, 12)} deg; s_cvx = {mp.nstr(mp.sqrt(2) * phi0, 12)}"
      f"; s_cvx - s_opt = {mp.nstr(mp.sqrt(2) * phi0 - s_opt, 6)}; H_lb(phi_opt) = {mp.nstr(Hlb_mp(phi_opt), 6)}")
eps_uniq = mp.findroot(lambda e: Hlb_mp(s_minus(e) / mp.sqrt(2)) - e / 2, (mp.mpf('0.46'), mp.mpf('0.485')), solver='anderson')
print(f"  eps_uniq (H_lb(s_-/sqrt2) = eps/2) = {mp.nstr(eps_uniq, 15)}; s_-(eps_uniq) = {mp.nstr(s_minus(eps_uniq), 12)}")
eps_cos = mp.findroot(lambda e: mp.cos(4 * s_minus(e) / mp.sqrt(2)) - e / 2, (mp.mpf('0.46'), mp.mpf('0.4896')), solver='anderson')
print(f"  same with the (numerically exact) bound cos(4 phi): eps limit = {mp.nstr(eps_cos, 12)}  (chapter: ~0.4803)")

print("  -- Delta4 thresholds --")
dF_of = lambda D: mp.asin(mp.sqrt(D)) / mp.sqrt(2)
th_of = lambda D: mp.asin(mp.sqrt(D)) / 2 * 180 / mp.pi
print(f"  Delta4 <= 0.960 -> d_F <= {mp.nstr(dF_of(mp.mpf('0.96')), 12)};  Delta4 <= 0.413 -> d_F <= {mp.nstr(dF_of(mp.mpf('0.413')), 12)},"
      f" theta <= {mp.nstr(th_of(mp.mpf('0.413')), 12)} deg")
print(f"  sin^2(2 phi_crit) = {mp.nstr(mp.sin(2 * phi_crit) ** 2, 12)};  margin s_crit - 0.968339183 = {mp.nstr(s_crit - dF_of(mp.mpf('0.96')), 8)}")
D_0493649 = mp.sin(mp.sqrt(2) * mp.mpf('0.493649')) ** 2
D_04936 = mp.sin(mp.sqrt(2) * mp.mpf('0.4936')) ** 2
print(f"  d_F bound 0.493649 corresponds to Delta4 = {mp.nstr(D_0493649, 10)} (eps4 <= {mp.nstr(D_0493649 - mp.mpf('0.413'), 6)})")
print(f"  IF1 'd_F < 0.4936'   holds iff 0.413 + eps4 < {mp.nstr(D_04936, 10)}, i.e. eps4 < {mp.nstr(D_04936 - mp.mpf('0.413'), 6)}")
print(f"  IF1 'theta_max < 20' holds iff eps4 < sin^2(40 deg) - 0.413 = {mp.nstr(mp.sin(mp.pi * 40 / 180) ** 2 - mp.mpf('0.413'), 6)}")
print(f"  sqrt2 * 20 deg = {mp.nstr(mp.sqrt(2) * mp.pi / 9, 10)} (not 0.493649)")


def eps4_sharp(d, delta):
    M = mp.sqrt(1 + delta)
    return mp.sqrt(d) * (M ** 3 + M ** 2 + M + 1) * (1 - mp.sqrt(1 - delta))


def eps4_loose(d, delta):  # eta := delta itself, M := 1   (the chapter draft's Lemma 1.18 reading)
    return mp.sqrt(d) * 4 * delta


delta = mp.mpf('1e-5')
print("  transport constant at delta_inv = 1e-5 (sharp: eta = 1 - sqrt(1-delta), M = sqrt(1+delta); loose: eta = delta, M = 1):")
for d in [4, 6, 8, 16]:
    for name, f in [("sharp", eps4_sharp), ("loose", eps4_loose)]:
        e4 = f(d, delta)
        sx = mp.sqrt((mp.mpf('0.413') - e4) / 2)
        print(f"    d={d:2d} {name}: eps4 = {mp.nstr(e4, 8):>12s}; s_exit,conv = {mp.nstr(sx, 9)}; exit cert d_F <= "
              f"{mp.nstr(dF_of(mp.mpf('0.413') + e4), 9)}, theta <= {mp.nstr(th_of(mp.mpf('0.413') + e4), 9)} deg;"
              f" d_F < 0.4936: {dF_of(mp.mpf('0.413') + e4) < mp.mpf('0.4936')}")
lo, hi = mp.mpf('0.4543785'), mp.mpf('0.4543795')
print(f"  eps4 interval implied by s_exit = 0.454379 (+-5e-7): [{mp.nstr(mp.mpf('0.413') - 2 * hi ** 2, 6)}, {mp.nstr(mp.mpf('0.413') - 2 * lo ** 2, 6)}]")

# unloaded comparison time from 0.968339 to s_exit (eps4 = 0 and sharp d = 16)
def Tcmp(a, b, e=0):
    return mp.quad(lambda s: mp.sqrt(2) / (Gam_mp(s) - e), [b, a])


s_in = dF_of(mp.mpf('0.96'))
print(f"  T(0.968339 -> 0.4544227) = {mp.nstr(Tcmp(s_in, mp.sqrt(mp.mpf('0.413') / 2)), 10)} /(eta mu);"
      f"  T(0.968339 -> s_exit(d=16, sharp)) = {mp.nstr(Tcmp(s_in, mp.sqrt((mp.mpf('0.413') - eps4_sharp(16, delta)) / 2)), 10)} /(eta mu)")
for m in [2, 3, 4, 8]:
    print(f"  equal-angle m={m}: admitted psi = {mp.nstr(mp.asin(mp.sqrt(mp.mpf('0.96') / m)) / 2 * 180 / mp.pi, 10)} deg")
print(f"  [time {time.time() - t0:.1f}s]")


# ---------------------------------------------------------------- matrix helpers (independent of T1lib)
def expm_skew(A):
    """exp(A) for real skew A via the Hermitian matrix iA."""
    w, V = np.linalg.eigh(1j * A)  # A = V diag(-i w) V^*
    return np.real((V * np.exp(-1j * w)) @ V.conj().T)


def vec2skew(x, d):
    A = np.zeros((d, d))
    A[np.triu_indices(d, 1)] = x
    return A - A.T


def unitskew(x, d):
    A = vec2skew(x, d)
    return A / np.linalg.norm(A)


def Rforce(Om, s):
    U = expm_skew(s * Om)
    return -np.sum(U ** 3 * (Om @ U))


def gfun(p):
    return SQ2 * (np.cos(p) ** 3 * np.sin(p) - p * np.sin(p) ** 2)


def rand_dir(d, kind):
    if kind == 0:
        x = rng.standard_normal(d * (d - 1) // 2)
        return unitskew(x, d)
    Qm, _ = np.linalg.qr(rng.standard_normal((d, d)))
    A = np.zeros((d, d))
    m = int(rng.integers(1, d // 2 + 1)) if d >= 2 else 1
    for k in range(m):
        u, v = Qm[:, 2 * k], Qm[:, 2 * k + 1]
        wgt = 1.0 if kind == 1 else rng.uniform(0.05, 1)
        A += wgt * (np.outer(v, u) - np.outer(u, v))
    if kind == 3:  # perturbed coordinate plane
        A = np.zeros((d, d)); A[1, 0], A[0, 1] = 1, -1
        A += 0.05 * vec2skew(rng.standard_normal(d * (d - 1) // 2), d)
    return A / np.linalg.norm(A)


print("\n=== R2. R(s;Om) - g(phi) >= 0, independent implementation ===")
# finite-difference validation of the R formula: R = d/ds Delta4(exp(s Om)) / 4
fd = 0.0
for _ in range(200):
    d = int(rng.integers(2, 10))
    Om = rand_dir(d, int(rng.integers(0, 4))) if d > 2 else unitskew(np.array([1.0]), 2)
    s = rng.uniform(0.05, 2.0); h = 1e-5
    D = lambda ss: d - np.sum(expm_skew(ss * Om) ** 4)
    fd = max(fd, abs((D(s + h) - D(s - h)) / (2 * h) / 4 - Rforce(Om, s)))
print(f"  max |FD derivative of E_disc/mu - R formula| = {fd:.2e}")
phis = [0.02, 0.1, 0.25, 0.37749, np.pi / 8, 0.5, 0.6985, np.pi / 4, 1.0, 1.2, 1.4, np.pi / 2]
worst_all = np.inf
for d in range(2, 10):
    m = d * (d - 1) // 2
    row = []
    for p in phis:
        s = SQ2 * p
        best = np.inf
        # random sampling
        for i in range(150 if d > 2 else 1):
            Om = rand_dir(d, i % 4) if d > 2 else unitskew(np.array([1.0]), 2)
            best = min(best, Rforce(Om, s) - gfun(p))
        # adversarial local searches
        if d > 2:
            for r in range(3):
                x0 = rng.standard_normal(m)
                res = minimize(lambda x: Rforce(unitskew(x, d), s), x0, method="L-BFGS-B", options={"maxiter": 150})
                best = min(best, res.fun - gfun(p))
            res = minimize(lambda x: Rforce(unitskew(x, d), s), rng.standard_normal(m), method="Nelder-Mead",
                           options={"maxiter": 1500, "xatol": 1e-10, "fatol": 1e-14})
            best = min(best, res.fun - gfun(p))
        row.append(best)
        worst_all = min(worst_all, best / p ** 5 if p < 0.2 else best)
    print(f"  d={d}: min(R-g) over phi grid: " + " ".join(f"{v:.2e}" for v in row))
    sys.stdout.flush()
print(f"  worst (R-g, normalised by phi^5 for phi < 0.2): {worst_all:.3e}  (coordinate-plane value (R-g)/phi^5 -> 2sqrt2/3 = {2 * SQ2 / 3:.4f})")
print("  outside the proved domain (phi > pi/2) the bound fails, so the domain restriction is needed:")
for d in [3, 4, 6, 8]:
    m = d * (d - 1) // 2
    out = []
    for p in [1.7, 2.2, 3.0]:
        s = SQ2 * p
        best = np.inf
        for r in range(6):
            res = minimize(lambda x: Rforce(unitskew(x, d), s), rng.standard_normal(m), method="L-BFGS-B", options={"maxiter": 150})
            best = min(best, res.fun - gfun(p))
        out.append(f"phi={p}: {best:+.3f}")
    print(f"    d={d}: min(R-g) " + ", ".join(out))
print(f"  [time {time.time() - t0:.1f}s]")


# ---------------------------------------------------------------- R3: Hessian bound
def so_basis(d):
    B = []
    for p in range(d):
        for q in range(p + 1, d):
            E = np.zeros((d, d)); E[p, q], E[q, p] = 1 / SQ2, -1 / SQ2
            B.append(E)
    return B


def hess_mat(U, B):
    """second derivative of Delta4/4 along U exp(tA): -sum[3 U^2 (UA)^2 + U^3 (U A^2)], polarised."""
    UB = [U @ b for b in B]
    U2, U3 = U ** 2, U ** 3
    n = len(B)
    H = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            H[i, j] = H[j, i] = -(3 * np.sum(U2 * UB[i] * UB[j]) + 0.5 * np.sum(U3 * (U @ (B[i] @ B[j] + B[j] @ B[i]))))
    return H


def Hlb(p):
    return np.cos(p) - 1.5 * np.sin(2 * p) ** 2 - p * np.sqrt((9 * (1 - np.cos(p)) + 2 * np.sin(p) ** 4) / 2)


print("\n=== R3. Hessian lower bound (Prop 1.9) and the cos(4 phi) profile ===")
# FD validation of hess_mat
d = 5; B = so_basis(d); U = expm_skew(0.6 * rand_dir(d, 0)); A = rand_dir(d, 0)
a = np.array([np.sum(A * b) for b in B])
E = lambda t: (d - np.sum((U @ expm_skew(t * A)) ** 4)) / 4
h = 1e-4
print(f"  FD check of the Hessian form: |FD - formula| = {abs((E(h) - 2 * E(0) + E(-h)) / h ** 2 - a @ hess_mat(U, B) @ a):.2e}")
print(f"  {'d':>2s} {'phi':>7s} {'adv min lambda_min':>19s} {'cos 4phi':>9s} {'H_lb':>9s}  {'max_A P1 - sin^2(2th)/2':>24s} {'min_A trUAA - cos th':>21s}")
worst_slack, worst_cos = np.inf, np.inf
for d in [3, 4, 5, 6, 7]:
    B = so_basis(d); m = d * (d - 1) // 2
    for p in [0.1, 0.25, 0.32, 0.36, 0.3789, np.pi / 8]:
        s = SQ2 * p
        f = lambda x: np.linalg.eigvalsh(hess_mat(expm_skew(s * unitskew(x, d)), B))[0]
        best = np.inf
        for r in range(4):
            x0 = rng.standard_normal(m) if r < 3 else np.eye(d)[1][:, None] @ np.eye(d)[0][None, :]
            if r == 3:
                x0 = vec2skew(rng.standard_normal(m), d) * 0.05; x0[1, 0] += 1; x0[0, 1] -= 1; x0 = x0[np.triu_indices(d, 1)]
            res = minimize(f, x0, method="Nelder-Mead", options={"maxiter": 600 if d <= 5 else 300})
            best = min(best, res.fun)
        for i in range(60):
            best = min(best, f(rng.standard_normal(m)))
        worst_slack = min(worst_slack, best - Hlb(p))
        worst_cos = min(worst_cos, best - np.cos(4 * p))
        # exact per-step maxima over A at a random U of this radius
        Om = rand_dir(d, int(rng.integers(0, 4)))
        U = expm_skew(s * Om)
        th = np.max(np.abs(np.linalg.eigvals(Om))) * s
        K1 = np.zeros((m, m)); K2 = np.zeros((m, m))
        UB = [U @ b for b in B]
        for i in range(m):
            for j in range(i, m):
                K1[i, j] = K1[j, i] = np.sum(U ** 2 * UB[i] * UB[j])
                K2[i, j] = K2[j, i] = -0.5 * np.trace(U @ (B[i] @ B[j] + B[j] @ B[i]))
        s1 = np.linalg.eigvalsh(K1)[-1] - 0.5 * np.sin(2 * th) ** 2
        s2 = np.linalg.eigvalsh(K2)[0] - np.cos(th)
        print(f"  {d:2d} {p:7.4f} {best:19.6f} {np.cos(4 * p):9.6f} {Hlb(p):9.6f}  {s1:24.2e} {s2:21.2e}")
    sys.stdout.flush()
print(f"  worst [adversarial lambda_min - H_lb] = {worst_slack:+.3e} (>= 0);  worst [adversarial lambda_min - cos 4phi] = {worst_cos:+.3e}")
print(f"  [time {time.time() - t0:.1f}s]")

# ---------------------------------------------------------------- R4: transport lemma (sharp eta)
print("\n=== R4. transport |Delta4(X) - Delta4(polar X)| <= sqrt d (M^3+M^2+M+1)(1 - sqrt(1-delta)), delta = ||X^T X - I||_F ===")


def polar_SO(X):
    Uu, sv, Vt = np.linalg.svd(X)
    return Uu @ Vt, sv


worst_ratio, worst_eta, n_eta = 0.0, 0.0, 0
for t in range(20000):
    d = int(rng.integers(2, 17))
    Q = expm_skew(rng.uniform(0, 3) * rand_dir(d, int(rng.integers(0, 4)))) if d > 2 else expm_skew(rng.uniform(0, 3) * unitskew(np.array([1.0]), 2))
    sc = 10 ** rng.uniform(-8, -1.3)
    if t % 3 == 0:
        S = rng.standard_normal((d, d)); S = (S + S.T) / 2
        X = Q @ (np.eye(d) + sc * S / np.linalg.norm(S))
    elif t % 3 == 1:
        X = Q @ np.diag(1 + sc * rng.uniform(-1, 1, d))
    else:
        v = np.zeros(d); v[rng.integers(d)] = 1
        X = Q @ (np.eye(d) - sc * np.outer(v, v))  # one singular value below 1: extremal for eta
    if np.linalg.det(X) <= 0:
        continue
    Qp, sv = polar_SO(X)
    dl = np.linalg.norm(X.T @ X - np.eye(d))
    if dl >= 1:
        continue
    M = np.sqrt(1 + dl)
    eta_s = dl / (1 + np.sqrt(1 - dl))  # = 1 - sqrt(1 - dl), written without cancellation
    e4 = np.sqrt(d) * (M ** 3 + M ** 2 + M + 1) * eta_s
    lhs = abs(np.sum(X ** 4) - np.sum(Qp ** 4))
    worst_ratio = max(worst_ratio, lhs / e4)
    if dl >= 1e-6:  # below this, ||X - Q||_F ~ delta/2 is dominated by O(1e-16) SVD round-off
        n_eta += 1
        worst_eta = max(worst_eta, np.linalg.norm(X - Qp) / eta_s)
print(f"  random (20000, d=2..16): max ratio = {worst_ratio:.6f} (<= 1);  max ||X - Q||_F / (1 - sqrt(1-delta)) over the {n_eta} samples with delta >= 1e-6 = {worst_eta:.9f} (<= 1, sharp)")
for e in [1e-5, 1e-3, 0.05]:
    for sgn in [+1, -1]:
        d = 8
        P = np.eye(d)[:, rng.permutation(d)]
        if np.linalg.det(P) < 0:
            P[:, 0] *= -1
        X = (1 + sgn * e) * P
        Qp, _ = polar_SO(X)
        dl = np.linalg.norm(X.T @ X - np.eye(d)); M = np.sqrt(1 + dl)
        e4 = np.sqrt(d) * (M ** 3 + M ** 2 + M + 1) * dl / (1 + np.sqrt(1 - dl))
        lhs = abs(np.sum(X ** 4) - np.sum(Qp ** 4))
        Mx = np.max(np.abs(X))
        bad = np.sqrt(d) * (Mx ** 3 + Mx ** 2 + Mx + 1) * dl / 2  # eta = delta/2 with M = max|X_ab|: NOT a valid bound
        print(f"  X = (1{'+' if sgn > 0 else '-'}{e:g}) P, d=8: ratio = {lhs / e4:.6f};"
              f"  loose eta=delta, M=1 ratio = {lhs / (np.sqrt(d) * 4 * dl):.6f};"
              f"  invalid eta=delta/2, M=max|X_ab| ratio = {lhs / bad:.6f}")
print(f"  [time {time.time() - t0:.1f}s]")

# ---------------------------------------------------------------- R5: entry lemma near the boundary
print("\n=== R5. entry lemma: Delta4(Q) < 1 => column argmax is a det+1 signed permutation, nearest, d_F < pi/(2sqrt2) ===")
viol = dict(n=0, perm=0, det=0, dist=0, hung=0)
maxratio = 0.0
for t in range(30000):
    d = int(rng.integers(2, 9))
    # base: 45-degree rotation in a random coordinate plane, composed with a random signed permutation, perturbed
    p, q = rng.choice(d, 2, replace=False)
    J = np.zeros((d, d)); J[q, p], J[p, q] = 1, -1
    P0 = np.eye(d)[:, rng.permutation(d)] * rng.choice([-1.0, 1.0], d)
    if np.linalg.det(P0) < 0:
        P0[:, 0] *= -1
    pert = 10 ** rng.uniform(-6, -0.5) * (rand_dir(d, int(rng.integers(0, 4))) if d > 2 else unitskew(np.array([1.0]), 2))
    Q = P0 @ expm_skew(np.pi / 4 * J) @ expm_skew(pert)
    D4 = d - np.sum(Q ** 4)
    if D4 >= 1:
        continue
    viol["n"] += 1
    rows = np.argmax(np.abs(Q), axis=0)
    if len(set(rows)) < d:
        viol["perm"] += 1; continue
    Pd = np.zeros((d, d)); Pd[rows, np.arange(d)] = np.sign(Q[rows, np.arange(d)])
    if np.linalg.det(Pd) < 0:
        viol["det"] += 1
    lam = np.linalg.eigvals(Pd.T @ Q)
    dist = np.sqrt(np.sum(np.angle(lam) ** 2))
    maxratio = max(maxratio, dist / (np.pi / (2 * SQ2)))
    if dist >= np.pi / (2 * SQ2):
        viol["dist"] += 1
    r_, c_ = linear_sum_assignment(-np.abs(Q))
    if not np.array_equal(r_[np.argsort(c_)], rows):
        viol["hung"] += 1
print(f"  {viol};  max d_F(Q, P0)/(pi/(2 sqrt2)) = {maxratio:.9f}")
# ---------------------------------------------------------------- R6: chordal decoding radius (Theorem 1.16(e))
print("\n=== R6. chordal decoding radius: ||Q - P||_F < sqrt(4 - 2 sqrt2) => column argmax of Q is P (Theorem 1.16(e)) ===")
CH = np.sqrt(4 - 2 * SQ2)
print(f"  sqrt(4 - 2 sqrt2) = {CH:.10f}   (s_crit = 0.9877867850 < it < pi/(2 sqrt2) = {np.pi / (2 * SQ2):.10f})")


def rand_SOd(d):
    Z = rng.standard_normal((d, d))
    Qm, Rm = np.linalg.qr(Z)
    Qm = Qm * np.sign(np.diag(Rm))
    if np.linalg.det(Qm) < 0:
        Qm[:, 0] *= -1
    return Qm


def rand_Bplus(d):
    P = np.eye(d)[:, rng.permutation(d)] * rng.choice([-1.0, 1.0], d)
    if np.linalg.det(P) < 0:
        P[:, 0] *= -1
    return P


def any_dir(d):
    return rand_dir(d, int(rng.integers(0, 4))) if d > 2 else unitskew(np.array([1.0]), 2)


# (a) the key inequality 2(1 - M_bb) <= d - tr M = ||M - I||_F^2 / 2 on SO(d)  (proof: det(S_b M) = -1, S_b = I - 2 e_b e_b^T)
worst_a = -np.inf
for t in range(20000):
    d = int(rng.integers(2, 13))
    M = rand_SOd(d) if t % 2 else expm_skew(rng.uniform(0, 4) * any_dir(d))
    worst_a = max(worst_a, np.max(2 * (1 - np.diag(M))) - (d - np.trace(M)))
adv = -np.inf
for d in [3, 4, 5, 6]:
    for k in range(6):
        def fa(x, d=d):
            M = expm_skew(vec2skew(x, d))
            return -(2 * (1 - M[0, 0]) - (d - np.trace(M)))
        r = minimize(fa, rng.standard_normal(d * (d - 1) // 2) * rng.uniform(0.2, 2), method="Nelder-Mead",
                     options={"maxiter": 4000, "xatol": 1e-10, "fatol": 1e-15})
        adv = max(adv, -r.fun)
print(f"  max_b 2(1-M_bb) - (d - tr M): random (20000 M in SO(d), d=2..12) max = {worst_a:+.3e};  adversarial (d=3..6) max = {adv:+.3e}   (<= 0)")


def chord_s(Om, target):
    """s >= 0 with ||exp(s Om) - I||_F = target (chord is increasing until the largest angle reaches pi)."""
    th = np.sort(np.abs(np.linalg.eigvalsh(1j * Om)))  # each plane angle appears twice (+-), kernel gives 0
    lo, hi = 0.0, np.pi / th[-1]
    for _ in range(80):
        mid = (lo + hi) / 2
        if np.sqrt(np.sum(4 * np.sin(mid * th / 2) ** 2)) < target:  # sum over +-theta_k of |e^{i s th} - 1|^2
            lo = mid
        else:
            hi = mid
    return lo


def col_margin(Q):
    A = np.sort(np.abs(Q), axis=0)
    return np.min(A[-1] - A[-2])


fails, min_marg = 0, np.inf
for t in range(20000):
    d = int(rng.integers(2, 13))
    Om = any_dir(d)
    s = chord_s(Om, CH * rng.uniform(0.3, 0.999999))
    P = rand_Bplus(d)
    Q = P @ expm_skew(s * Om)
    rows = np.argmax(np.abs(Q), axis=0)
    Pd = np.zeros((d, d)); Pd[rows, np.arange(d)] = np.sign(Q[rows, np.arange(d)])
    if not np.array_equal(Pd, P):
        fails += 1
    min_marg = min(min_marg, col_margin(Q))
print(f"  20000 random Q = P exp(s Om) with chord ||Q - P||_F in [0.3, 1) x sqrt(4-2sqrt2): argmax != P in {fails} cases;"
      f" min column margin = {min_marg:.3e}")
adv_m = np.inf
for d in [3, 4, 6]:
    for k in range(4):
        def fm(x, d=d):
            Om = unitskew(x, d)
            return col_margin(expm_skew(chord_s(Om, 0.999 * CH) * Om))
        r = minimize(fm, rng.standard_normal(d * (d - 1) // 2), method="Nelder-Mead", options={"maxiter": 600})
        adv_m = min(adv_m, r.fun)
R45 = np.eye(4); R45[:2, :2] = [[np.cos(np.pi / 4), -np.sin(np.pi / 4)], [np.sin(np.pi / 4), np.cos(np.pi / 4)]]
print(f"  adversarial min column margin at chord 0.999 x sqrt(4-2sqrt2) (d=3,4,6): {adv_m:.4e} (> 0);"
      f"  45-degree coordinate rotation: chord = {np.linalg.norm(R45 - np.eye(4)):.10f}, margin = {col_margin(R45):.1e} (tight)")
print(f"  [time {time.time() - t0:.1f}s]")

# ---------------------------------------------------------------- R7: direct decoding of X with the sharp delta threshold
print("\n=== R7. direct decoding of X (Corollary 1.19(i)) with the sharp threshold delta = ||X^T X - I||_F < 0.02809 ===")
HALF = (np.sqrt(0.52) - np.sqrt(0.48)) / 2
DMAX = 1 - (1 - HALF) ** 2
print(f"  half gap (sqrt0.52 - sqrt0.48)/2 = {HALF:.9f};  1 - sqrt(1 - delta) < half gap  <=>  delta < {DMAX:.9f}")


def decode(A):
    rows = np.argmax(np.abs(A), axis=0)
    return tuple(rows), tuple(np.sign(A[rows, np.arange(A.shape[1])]).astype(int))


mism = ntest = 0
worst_ratio7 = 0.0
for t in range(8000):
    d = int(rng.integers(2, 17))
    Q = rand_Bplus(d) @ expm_skew(rng.uniform(0, 1.2) * any_dir(d))
    if d - np.sum(Q ** 4) > 0.96:
        continue
    A = np.abs(Q)
    order = np.argsort(A, axis=0)
    gaps = A[order[-1], np.arange(d)] - A[order[-2], np.arange(d)]
    b = int(np.argmin(gaps)); a1, a2 = order[-1, b], order[-2, b]
    z = np.zeros(d); z[a1] = -np.sign(Q[a1, b]); z[a2] = np.sign(Q[a2, b])
    Z = np.outer(z, np.eye(d)[b])
    S = (Q.T @ Z + Z.T @ Q) / 2  # symmetric, so polar(Q (I + cS)) = Q exactly while I + cS > 0
    S = S / np.linalg.norm(S)
    lo, hi = 0.0, 0.5
    for _ in range(80):
        c = (lo + hi) / 2
        if np.linalg.norm(2 * c * S + c * c * S @ S) < 0.999 * DMAX:
            lo = c
        else:
            hi = c
    X = Q @ (np.eye(d) + lo * S)
    dl = np.linalg.norm(X.T @ X - np.eye(d))
    ntest += 1
    worst_ratio7 = max(worst_ratio7, np.linalg.norm(X - Q) / (dl / (1 + np.sqrt(1 - dl))))
    if decode(X) != decode(Q):
        mism += 1
print(f"  adversarial X = Q(I + cS) with delta = 0.999 x {DMAX:.5f}: decode(X) != decode(Q) in {mism}/{ntest};"
      f"  max ||X - Q||_F / (1 - sqrt(1-delta)) = {worst_ratio7:.6f} (<= 1)")
print(f"[total time {time.time() - t0:.1f}s]")
