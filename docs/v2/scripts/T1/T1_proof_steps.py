"""Chapter 1, script (b): numerical checks of every intermediate inequality used in the proofs of
Theorem 1.5 (radial bound), Lemma 1.6 (shape of k), Lemma 1.4 (torque & Hessian budgets of E_s),
Proposition 1.9 (Hessian lower bound H_lb), the curvature/convexity facts and the crystal spacing.
Random sampling over several direction families + adversarial minimisation of each slack.
Run: OMP_NUM_THREADS=1 python3 -I T1_proof_steps.py
"""
import itertools
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # keep the script directory and the cwd free of __pycache__
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize, brentq
from T1lib import (SQ2, g, k_fun, H_lb, Gam, skew, vec2skew, unit, rand_skew, rand_SO, proof_terms, dF, rot_angles,
                   hess_matrix, hess_min, so_basis, delta4, coord_plane, radial)

rng = np.random.default_rng(7)
t0 = time.time()
KINDS = ["gauss", "planes", "equal", "near_coord", "coord_multi"]


def canon(Om):
    """canonical form Om = sum_k theta_k (v_k u_k^T - u_k v_k^T); returns thetas, U-list, V-list, kernel basis."""
    d = Om.shape[0]
    w, V = np.linalg.eigh(1j * Om)  # Hermitian; eigenvalues +-theta_k, 0
    thetas, us, vs = [], [], []
    for i in range(d):
        if w[i] > 1e-12:
            z = V[:, i]  # i Om z = w z  => Om z = -i w z ; z = (u + i v)/sqrt2 up to phase
            a, b = np.real(z) * SQ2, np.imag(z) * SQ2
            # Om a = w b, Om b = -w a  (check orientation; flip if needed)
            if np.linalg.norm(Om @ a - w[i] * b) > 1e-8:
                b = -b
            thetas.append(w[i]); us.append(a); vs.append(b)
    return np.array(thetas), np.array(us), np.array(vs)


print("=== Part 1: intermediate steps of Theorem 1.5 (random, 30000 samples, d = 2..14) ===")
worst = dict(sigma_const=0.0, sum_sigma2=0.0, qbb_formula=0.0, qbb_ge_cosmax=np.inf, alpha_le_phi=np.inf,
             alpha_le_ssigma=np.inf, T1_step=np.inf, T1_final=np.inf, T2_cs=np.inf, T2_final=np.inf,
             sin_concave=np.inf, R_minus_g=np.inf)
for trial in range(30000):
    d = int(rng.integers(2, 15))
    kind = KINDS[trial % 5] if d >= 3 else "gauss"
    Om = rand_skew(rng, d, kind)
    phi = rng.uniform(1e-3, np.pi / 2)
    s = SQ2 * phi
    pt = proof_terms(Om, s)
    U, T1, T2, sig, alpha, dg = pt["U"], pt["T1"], pt["T2"], pt["sigma"], pt["alpha"], pt["diag"]
    # (a) sigma_b constant: |Om q_b(s)| = |Om e_b|, sum sigma^2 = 1
    worst["sigma_const"] = max(worst["sigma_const"], np.max(np.abs(np.linalg.norm(Om @ U, axis=0) - sig)))
    worst["sum_sigma2"] = max(worst["sum_sigma2"], abs(np.sum(sig ** 2) - 1))
    # (b) q_bb = sum_k rho_bk^2 cos(s theta_k) + |z_b|^2
    th, us, vs = canon(Om)
    rho2 = us ** 2 + vs ** 2  # (k, b)
    z2 = 1 - rho2.sum(axis=0)
    qbb = (rho2 * np.cos(s * th)[:, None]).sum(axis=0) + z2
    worst["qbb_formula"] = max(worst["qbb_formula"], np.max(np.abs(qbb - dg)))
    worst["qbb_ge_cosmax"] = min(worst["qbb_ge_cosmax"], np.min(dg - np.cos(s * th.max())))
    worst["alpha_le_phi"] = min(worst["alpha_le_phi"], phi - alpha.max())
    worst["alpha_le_ssigma"] = min(worst["alpha_le_ssigma"], np.min(s * sig - alpha))
    # (c) T1 >= 2 cos^3 phi sum_k theta_k sin(s theta_k) >= sqrt2 cos^3 phi sin phi
    step = 2 * np.cos(phi) ** 3 * np.sum(th * np.sin(s * th))
    worst["T1_step"] = min(worst["T1_step"], T1 - step)
    worst["T1_final"] = min(worst["T1_final"], T1 - SQ2 * np.cos(phi) ** 3 * np.sin(phi))
    tk = SQ2 * th
    worst["sin_concave"] = min(worst["sin_concave"], np.sum(tk * np.sin(phi * tk)) - np.sin(phi))
    # (d) |T2| <= sum_b sin^3(alpha_b) sigma_b <= sqrt2 phi sin^2 phi
    cs = np.sum(np.sin(alpha) ** 3 * sig)
    worst["T2_cs"] = min(worst["T2_cs"], cs - abs(T2))
    worst["T2_final"] = min(worst["T2_final"], SQ2 * phi * np.sin(phi) ** 2 - cs)
    worst["R_minus_g"] = min(worst["R_minus_g"], T1 + T2 - g(phi))
for kk, v in worst.items():
    tag = "(max abs error)" if kk in ("sigma_const", "sum_sigma2", "qbb_formula") else "(min slack, must be >= 0)"
    print(f"  {kk:<16s} {v:+.3e}  {tag}")
print(f"  [time {time.time() - t0:.1f}s]")

print("\n=== Part 1b: adversarial minimisation of the two slacks (L-BFGS, FD gradient), d = 3..7 ===")


def slack_T1(x, d, phi):
    Om = unit(vec2skew(x, d))
    pt = proof_terms(Om, SQ2 * phi)
    return pt["T1"] - SQ2 * np.cos(phi) ** 3 * np.sin(phi)


def slack_T2(x, d, phi):
    Om = unit(vec2skew(x, d))
    pt = proof_terms(Om, SQ2 * phi)
    return SQ2 * phi * np.sin(phi) ** 2 - abs(pt["T2"])


for d in [3, 4, 5, 6, 7]:
    m = d * (d - 1) // 2
    out = []
    for phi in [0.1, 0.37749, 0.7, 1.2, np.pi / 2]:
        b1 = b2 = np.inf
        for r in range(4):
            x0 = rng.standard_normal(m)
            b1 = min(b1, minimize(slack_T1, x0, args=(d, phi), method="L-BFGS-B", options={"maxiter": 200}).fun)
            b2 = min(b2, minimize(slack_T2, x0, args=(d, phi), method="L-BFGS-B", options={"maxiter": 200}).fun)
        out.append(f"phi={phi:.3f}: T1-slack {b1:+.2e}, T2-slack {b2:+.2e}")
    print(f"  d={d}: " + "; ".join(out))
    sys.stdout.flush()
print(f"  [time {time.time() - t0:.1f}s]")

print("\n=== Part 2: shape of k(phi) = cos^3 sin - phi sin^2 and the chord bound (Lemma 1.6, Cor. 1.7) ===")
ph = np.linspace(0, np.pi / 2, 200001)
kk = k_fun(ph)
k2 = -np.sin(2 * ph) * (5 * np.cos(ph) ** 2 - 3 * np.sin(ph) ** 2 + 2) - 2 * ph * np.cos(2 * ph)
mask = (ph > 0) & (ph <= np.pi / 4)
print(f"  max k'' on (0, pi/4]          = {k2[mask].max():.6e}  (< 0)")
print(f"  max k on [pi/4, pi/2]         = {kk[ph >= np.pi / 4].max():.6e}  (< 0)")
po = 0.37749011544419500881
sl = k_fun(po) / po
m2 = ph <= po
print(f"  min [k(phi) - (k(phi_opt)/phi_opt) phi] on [0, phi_opt] = {np.min(kk[m2] - sl * ph[m2]):.3e}  (>= 0)")
print(f"  argmax k = {ph[np.argmax(kk)]:.8f} (phi_opt = {po:.8f}); zero crossing near "
      f"{ph[np.where(np.diff(np.sign(kk[1:])))[0][0] + 1]:.8f}")
eps_prov = 2 * k_fun(po)
s_opt = SQ2 * po
viol_up = viol_lo = np.inf
for e in np.linspace(1e-4, eps_prov - 1e-9, 2000):
    sm = brentq(lambda s: Gam(s) - e, 1e-12, s_opt)
    viol_up = min(viol_up, s_opt / eps_prov * e - sm)
    viol_lo = min(viol_lo, sm - e / SQ2)
print(f"  min over eps of (slope*eps - s_-(eps)) = {viol_up:.3e}  (>= 0);  min of (s_-(eps) - eps/sqrt2) = {viol_lo:.3e} (>= 0)")
print(f"  Gam(s) <= sqrt2 s on [0, s_opt]: max(Gam - sqrt2 s) = {np.max(Gam(SQ2 * ph[m2]) - SQ2 * SQ2 * ph[m2]):.3e} (<= 0)")

print("\n=== Part 3: torque and Hessian budgets of E_s = (kappa/2)||x - U y||^2 (Lemma 1.4) ===")
wt = wh = 0.0
for trial in range(20000):
    d = int(rng.integers(2, 13))
    U = rand_SO(rng, d)
    x, y = rng.standard_normal(d), rng.standard_normal(d)
    kappa = rng.uniform(0.1, 3)
    gS = -kappa * U @ skew(U.T @ np.outer(x, y))
    wt = max(wt, np.linalg.norm(gS) / (kappa * np.linalg.norm(x) * np.linalg.norm(y) / SQ2))
    A = rand_skew(rng, d, "gauss" if d >= 3 else "gauss")
    hS = -kappa * x @ U @ A @ A @ y
    wh = max(wh, abs(hS) / (kappa * np.linalg.norm(x) * np.linalg.norm(y) / 2))
print(f"  max ||grad E_s||_F / (kappa|x||y|/sqrt2)       = {wt:.6f}  (<= 1)")
print(f"  max |Hess E_s[UA,UA]| / (kappa|x||y|/2), |A|=1 = {wh:.6f}  (<= 1)")
# equality case of the torque bound: x = U z, y orthogonal to z
d = 5
U = rand_SO(rng, d)
z = unit(rng.standard_normal(d)); yv = rng.standard_normal(d); yv -= yv @ z * z; yv = unit(yv)
gS = -U @ skew(U.T @ np.outer(U @ z, yv))
print(f"  equality example (x = U z, y _|_ z): ratio = {np.linalg.norm(gS) * SQ2:.12f}")

print("\n=== Part 4: Hessian lower bound H_lb (Proposition 1.9) ===")
worst4 = dict(P1=np.inf, P1phi=np.inf, trUA2=np.inf, U3=np.inf, H=np.inf)
Bcache = {}
for trial in range(6000):
    d = int(rng.integers(3, 9))
    if d not in Bcache:
        Bcache[d] = so_basis(d)
    Om = rand_skew(rng, d, KINDS[trial % 5])
    phi = rng.uniform(1e-3, np.pi / 4)
    U = expm(SQ2 * phi * Om)
    A = rand_skew(rng, d, "gauss")
    W = U @ A
    P1 = np.sum(U ** 2 * W ** 2)
    thmax = rot_angles(U).max()
    # P1 <= sin^2(2 theta_max)/2 <= sin^2(2 phi)/2  (column argument with u = U e_b, w = U A e_b, u . w = 0)
    worst4["P1"] = min(worst4["P1"], 0.5 * np.sin(2 * thmax) ** 2 - P1)
    worst4["P1phi"] = min(worst4["P1phi"], 0.5 * np.sin(2 * phi) ** 2 - P1)
    worst4["trUA2"] = min(worst4["trUA2"], -np.trace(U @ A @ A) - np.cos(phi))
    worst4["U3"] = min(worst4["U3"], phi ** 2 * (9 * (1 - np.cos(phi)) + 2 * np.sin(phi) ** 4)
                       - np.sum((U ** 3 - np.eye(d)) ** 2))
    if trial % 6 == 0:
        worst4["H"] = min(worst4["H"], hess_min(U, Bcache[d]) - H_lb(phi))
for kk, v in worst4.items():
    print(f"  {kk:<6s} min slack = {v:+.3e}  (>= 0)")
print("  adversarial minimisation of lambda_min(Hess E_disc(exp(s Om))) over unit Om (L-BFGS, FD gradient):")
print(f"  {'d':>3s} {'phi':>8s} {'min lambda_min':>15s} {'cos(4phi)':>10s} {'H_lb(phi)':>10s}")
for d in [3, 4, 5, 6]:
    B = so_basis(d)
    m = d * (d - 1) // 2
    for phi in [0.1, 0.2, 0.3, 0.318185, 0.35]:
        f = lambda x: hess_min(expm(SQ2 * phi * unit(vec2skew(x, d))), B)
        best = np.inf
        starts = [vec2skew(rng.standard_normal(m), d) for _ in range(3)] + [coord_plane(d) * SQ2 + 0.1 * vec2skew(rng.standard_normal(m), d)]
        for X0 in starts:
            x0 = X0[np.triu_indices(d, 1)]
            r = minimize(f, x0, method="L-BFGS-B", options={"maxiter": 60})
            best = min(best, r.fun)
        print(f"  {d:3d} {phi:8.4f} {best:15.6f} {np.cos(4 * phi):10.6f} {H_lb(phi):10.6f}")
    sys.stdout.flush()
print(f"  [time {time.time() - t0:.1f}s]")

print("\n=== Part 5: sectional curvature of (SO(d), <X,Y> = tr X^T Y) and ball convexity ===")
for d in [3, 4, 5, 6]:
    m = d * (d - 1) // 2

    def negK(z):
        X = vec2skew(z[:m], d); Y = vec2skew(z[m:], d)
        den = np.sum(X * X) * np.sum(Y * Y) - np.sum(X * Y) ** 2
        C = X @ Y - Y @ X
        return -0.25 * np.sum(C * C) / den

    best = 0
    for r in range(10):
        res = minimize(negK, rng.standard_normal(2 * m), method="L-BFGS-B")
        best = max(best, -res.fun)
    print(f"  d={d}: max sectional curvature found = {best:.6f}  (text uses ||[X,Y]|| <= 2|X||Y|, i.e. K <= 1; Boettcher-Wenzel gives 1/2)")
# convexity sanity check: points on minimizing geodesics between two points of B(I, r) stay in B(I, r)
viol = -np.inf
for trial in range(3000):
    d = int(rng.integers(3, 9))
    r = rng.uniform(0.2, 1.0)
    U1 = expm(r * rng.uniform(0, 1) * rand_skew(rng, d, KINDS[trial % 5]))
    U2 = expm(r * rng.uniform(0, 1) * rand_skew(rng, d, KINDS[(trial + 2) % 5]))
    # geodesic U1 exp(t log(U1^T U2))
    from scipy.linalg import logm
    L = np.real(logm(U1.T @ U2)); L = 0.5 * (L - L.T)
    rmax = max(dF(U1), dF(U2))
    for t in np.linspace(0, 1, 11):
        viol = max(viol, dF(U1 @ expm(t * L)) - rmax)
print(f"  max over 3000 random pairs in balls of radius <= 1 of [d(I, geodesic point) - max endpoint distance] = {viol:.3e} (<= 0)")

print("\n=== Part 6: spacing of B_d^+ (min d_F between distinct crystal points = pi/sqrt2) ===")
for d in [2, 3, 4, 5]:
    best = np.inf
    for perm in itertools.permutations(range(d)):
        for signs in itertools.product([-1.0, 1.0], repeat=d):
            P = np.eye(d)[:, list(perm)] * np.array(signs)
            if np.linalg.det(P) < 0 or np.allclose(P, np.eye(d)):
                continue
            best = min(best, dF(P))
    print(f"  d={d}: min_(P in B_d^+, P != I) d_F(I,P) = {best:.12f}   (pi/sqrt2 = {np.pi / SQ2:.12f})")
print("\n=== Part 7: partial results on the sharp conjecture (Proposition 1.22) ===")


def Q4_formula(Om):
    S2 = -np.diag(Om @ Om)  # sigma_b^2
    off = Om ** 4
    return np.trace(np.linalg.matrix_power(Om, 4)) / 6 + 1.5 * np.sum(S2 ** 2) + np.sum(off) - np.sum(np.diag(off))


# (b) leading order: Delta4(exp(s Om)) = 2 s^2 - Q4 s^4 + O(s^6), Q4 <= 4/3
err, q4max = 0.0, 0.0
for t in range(3000):
    d = int(rng.integers(2, 11))
    Om = rand_skew(rng, d, KINDS[t % 5] if d >= 3 else "gauss")
    q4 = Q4_formula(Om)
    q4max = max(q4max, q4)
    s1, s2 = 0.02, 0.01  # Richardson-type estimate of the s^4 coefficient
    c1 = (2 * s1 ** 2 - delta4(expm(s1 * Om))) / s1 ** 4
    c2 = (2 * s2 ** 2 - delta4(expm(s2 * Om))) / s2 ** 4
    est = (4 * c2 - c1) / 3
    err = max(err, abs(est - q4))
print(f"  s^4 coefficient: max |numerical - formula| = {err:.2e};  max Q4 over 3000 random unit Om = {q4max:.6f} (<= 4/3 = 1.333333)")
best = 0.0
for d in [3, 4, 6, 8]:
    m = d * (d - 1) // 2
    for i in range(6):
        r = minimize(lambda x: -Q4_formula(unit(vec2skew(x, d))), rng.standard_normal(m), method="L-BFGS-B")
        best = max(best, -r.fun)
print(f"  adversarial max Q4 (L-BFGS, d = 3,4,6,8) = {best:.12f}   coordinate plane: {Q4_formula(coord_plane(5)):.12f}")
# (a) multi-coordinate-plane directions: R = sum_k t_k sin(4 phi t_k)/(2 sqrt2) >= sin(4 phi)/(2 sqrt2)
wmc = np.inf
for t in range(20000):
    m_ = int(rng.integers(1, 7))
    tk = np.abs(rng.standard_normal(m_)); tk /= np.linalg.norm(tk)
    phi = rng.uniform(0, np.pi / 4)
    wmc = min(wmc, np.sum(tk * np.sin(4 * phi * tk)) - np.sin(4 * phi))
d = 12
Om = np.zeros((d, d))
tk = np.abs(rng.standard_normal(6)); tk /= np.linalg.norm(tk)
for k in range(6):
    Om[2 * k + 1, 2 * k] = tk[k] / SQ2; Om[2 * k, 2 * k + 1] = -tk[k] / SQ2
phi = 0.3
print(f"  multi-coordinate-plane: min [sum t_k sin(4 phi t_k) - sin(4 phi)] = {wmc:+.2e} (>= 0); formula vs direct R at d=12:"
      f" {abs(np.sum(tk * np.sin(4 * phi * tk)) / (2 * SQ2) - radial(Om, SQ2 * phi)):.1e}")
print(f"[total time {time.time() - t0:.1f}s]")
