"""T6 / non-negativity of F_CH (v2.0 §7) and of every term of L (v2.0 §3.1, v1.1 (3.6)-(3.10)).
 1. Phi_MH: inf Phi_MH = Phi_0 - Phi_0^*, Phi_0^* = sup_x [beta^-1 lse(beta K^T x) - gamma/2 |x|^2];
    bounds max(ln N/beta, Kmax^2/(2 gamma)) <= Phi_0^* <= ln N/beta + Kmax^2/(2 gamma); gamma_q = 0 -> unbounded below.
 2. E_anchor^spec: min over SO(d) = -(mu d/2) ln(c_U + 1), attained only at U = U_base.
 3. E_pot with indefinite A (comp: A in Sym(d_c)): inf = -|a|/2 - a^2/(4 lam).
 4. E_cell^(3): cubic, unbounded below alone; with comp Higgs bounded below, tight offset ~ kappa^2/(16 lam).
 5. E_mc (v1.1: -gamma_mc <phi_mem, W tanh(phi_comp)>): linear in phi_mem; offset <= b + b^2/(4 lam_mem), b = gamma ||W|| sqrt(d_c).
"""
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp, softmax
from scipy.linalg import expm

rng = np.random.default_rng(66)

print("=== 1. Phi_0^* for the modern-Hopfield query energy")
def phi0_star(K, beta, gam):
    d, N = K.shape
    f = lambda x: -(logsumexp(beta * (K.T @ x)) / beta - 0.5 * gam * x @ x)
    g = lambda x: -(K @ softmax(beta * (K.T @ x)) - gam * x)
    starts = [np.zeros(d)] + [K[:, m] / gam for m in range(min(N, 64))] + \
             [rng.standard_normal(d) * np.linalg.norm(K, axis=0).max() / gam for _ in range(16)]
    best, xb = -np.inf, None
    for x0 in starts:
        r = minimize(f, x0, jac=g, method="L-BFGS-B", options={"gtol": 1e-12, "ftol": 1e-15, "maxiter": 2000})
        if -r.fun > best:
            best, xb = -r.fun, r.x
    return best, xb

worst_ratio = []
for d, N in ((4, 4), (16, 32), (16, 256), (64, 1024)):
    for beta in (0.5, 2.0, 8.0):
        for gam in (0.5, 1.0, 2.0):
            K = rng.standard_normal((d, N)) / np.sqrt(d)
            Km = np.linalg.norm(K, axis=0).max()
            ps, xs = phi0_star(K, beta, gam)
            lo, hi = max(np.log(N) / beta, Km ** 2 / (2 * gam)), np.log(N) / beta + Km ** 2 / (2 * gam)
            fp = np.linalg.norm(gam * xs - K @ softmax(beta * K.T @ xs))
            assert lo - 1e-9 <= ps <= hi + 1e-9
            worst_ratio.append(ps / hi)
            if (beta, gam) in ((0.5, 0.5), (8.0, 2.0)):
                print("  d=%2d N=%4d beta=%.1f gamma=%.1f: Phi0* = %.5f in [%.5f, %.5f]; fixed-point residual |gamma x - K softmax| = %.1e" % (
                    d, N, beta, gam, ps, lo, hi, fp))
print("  all 36 cases inside the bounds; Phi0*/upper in [%.3f, %.3f]" % (min(worst_ratio), max(worst_ratio)))
# random-point check of Phi_MH >= 0 with Phi_0 = Phi_0^*, and the outline's form without Phi_0
K = rng.standard_normal((16, 32)) / 4.0; beta, gam = 2.0, 1.0
ps, xs = phi0_star(K, beta, gam)
X = np.concatenate([rng.standard_normal((100000, 16)) * 0.3, xs + rng.standard_normal((100000, 16)) * 0.05])
vals = -logsumexp(beta * X @ K, axis=1) / beta + 0.5 * gam * np.sum(X * X, 1)
print("  2e5 queries near 0 and near the minimiser: min (Phi_MH - Phi_0) = %.5f ; Phi0* = %.5f ; with Phi_0 = Phi0*: min Phi_MH = %.2e (>= 0), at minimiser %.1e ; with Phi_0 = 0: min Phi_MH = %.5f < 0" % (
    vals.min(), ps, vals.min() + ps, -(logsumexp(beta * K.T @ xs) / beta) + 0.5 * gam * xs @ xs + ps, vals.min()))
u = K[:, 0] / np.linalg.norm(K[:, 0])
print("  gamma_q = 0: Phi_MH - Phi_0 along key direction at |x| = 10, 100, 1000: %s  -> unbounded below" %
      np.round([-logsumexp(beta * K.T @ (s * u)) / beta for s in (10, 100, 1000)], 2))

print("\n=== 2. spectral anchor E = -(mu/2) ln det(c I + sym(U^T B)) on SO(d), mu = 1")
def haar_so(d):
    Q, R = np.linalg.qr(rng.standard_normal((d, d)))
    Q = Q * np.sign(np.diag(R))
    if np.linalg.det(Q) < 0:
        Q[:, 0] = -Q[:, 0]
    return Q
def anchor(U, B, c):
    S = 0.5 * (U.T @ B + B.T @ U)
    return -0.5 * np.linalg.slogdet(c * np.eye(len(U)) + S)[1]
for c in (1.5, 2.0, 5.0):
    for d in (2, 3, 4, 8):
        B = haar_so(d)
        rnd = min(anchor(haar_so(d), B, c) for _ in range(5000))
        best, dist = np.inf, None
        for rep in range(6):
            U = haar_so(d)
            for it in range(3000):
                S = 0.5 * (U.T @ B + B.T @ U)
                X = np.linalg.inv(c * np.eye(d) + S)
                GE = -0.5 * B @ X
                A = U.T @ GE; A = 0.5 * (A - A.T)
                U = U @ expm(-0.5 * A)
            v = anchor(U, B, c)
            if v < best:
                best, dist = v, np.linalg.norm(U - B)
        print("  c_U=%.1f d=%d: E(U_base) = %.6f = -(d/2)ln(c+1) = %.6f | min over 5000 Haar draws %.6f | Riemannian descent min %.6f at |U-U_base|_F = %.1e" % (
            c, d, anchor(B, B, c), -0.5 * d * np.log(c + 1), rnd, best, dist))

print("\n=== 3. E_pot site with indefinite A: inf_phi lam/4(|phi|^2-1)^2 + phi^T A phi/2 vs -|a|/2 - a^2/(4 lam)")
for lam in (0.5, 1.0, 4.0):
    for a in (-0.5, -2.0):
        Q = haar_so(4); A = Q @ np.diag([a, 0.3, 1.0, 2.0]) @ Q.T
        f = lambda p: lam / 4 * (p @ p - 1) ** 2 + 0.5 * p @ A @ p
        m = min(minimize(f, rng.standard_normal(4), method="BFGS", options={"gtol": 1e-12}).fun for _ in range(20))
        print("  lam=%.1f a_min=%+.1f: numerical inf %.6f | formula %.6f" % (lam, a, m, -abs(a) / 2 - a * a / (4 * lam)))
print("  lam = 0 (sig sector) with a_min < 0: E_pot -> -infinity (quadratic with negative direction)")

print("\n=== 4. E_cell^(3) = kappa/8 prod_r (1 - sigma_r <phi_r, e_r>)")
print("  alone, phi_2 = phi_3 = 0, sigma_1<phi_1,e_1> = t: E = kappa/8 (1 - t) -> t = 10, 100, 1000: %s (kappa = 1)" %
      [1 / 8 * (1 - t) for t in (10, 100, 1000)])
dc = 3
for lam in (1.0, 4.0):
    for kap in (0.25, 1.0, 4.0, 16.0):
        e = rng.standard_normal((3, dc)); e /= np.linalg.norm(e, axis=1, keepdims=True)
        sg = np.array([1.0, -1.0, 1.0])
        def Ec(z):
            P = z.reshape(3, dc)
            return np.sum(lam / 4 * (np.sum(P * P, 1) - 1) ** 2) + kap / 8 * np.prod(1 - sg * np.sum(P * e, 1))
        best = min(minimize(Ec, rng.standard_normal(3 * dc), method="BFGS", options={"gtol": 1e-12}).fun for _ in range(60))
        rr = np.linspace(0, 20, 200001)
        site = np.max(kap / 24 * (1 + rr) ** 3 - lam / 4 * (rr * rr - 1) ** 2)
        print("  lam=%.0f kappa=%5.2f: joint inf over one cell %.6f | -kappa^2/(16 lam) = %.6f | rigorous site-wise offset 3*%.4f = %.4f" % (
            lam, kap, best, -kap ** 2 / (16 * lam), site, 3 * site))

print("\n=== 5. E_mc = -gamma <phi_mem, W tanh(phi_comp)> at a boundary port (d_m = 6, d_c = 4, gamma = 1)")
dm = 6
W = rng.standard_normal((dm, 4)) / 2
for lam_m in (0.5, 1.0, 4.0):
    b = np.linalg.norm(W, 2) * np.sqrt(4)
    def Em(z):
        pm, pc = z[:dm], z[dm:]
        return lam_m / 4 * (pm @ pm - 1) ** 2 + 1.0 / 4 * (pc @ pc - 1) ** 2 - pm @ W @ np.tanh(pc)
    best = min(minimize(Em, rng.standard_normal(dm + 4) * 2, method="BFGS", options={"gtol": 1e-12}).fun for _ in range(60))
    print("  lam_mem=%.1f: joint inf (with comp Higgs lam_c = 1) %.5f | rigorous bound -(b + b^2/(4 lam)) = %.5f (b = %.4f)" % (
        lam_m, best, -(b + b * b / (4 * lam_m)), b))
print("  E_mc alone along phi_mem = s W tanh(phi_comp): linear in s -> unbounded below without the mem Higgs/mass term")
