"""T6 / IR-Coarse RB (v2.0 Thm C.4 and §10.2 item 5).
 (a) Gaussian E = 1/2 phi^T H phi - b^T phi, ANY full-column-rank P (not orthogonal), ANY complement W:
     c | phi_UV ~ N(-(P^T H P)^{-1} P^T (H phi_UV - b), T (P^T H P)^{-1}); RB unbiased, Var reduced;
     the estimator depends on range(P) only (not on W, not on orthogonality).
 (b) quartic counterexample: the Gaussian closed form (built from H) is biased; bias ~ lambda for weak anharmonicity.
 (c) correct general estimators: exact conditional (quadrature), inner MCMC started at the current coarse state,
     Stein control variate with zero mean under the TRUE measure.
 (d) scale of variance reduction for site_mass on an L=32 massive Gaussian lattice (exact formulas).
"""
import numpy as np

rng = np.random.default_rng(31)
T = 1.0

# ------------------------------------------------------------------ (a)
print("=== (a) Gaussian: conditional law of the coarse coordinate, oblique complement, non-orthogonal P")
n, nc = 6, 2
X = rng.standard_normal((n, n)); H = X @ X.T + 0.5 * np.eye(n)
b = rng.standard_normal(n)
P = rng.standard_normal((n, nc)) * np.array([1.0, 3.0])          # columns of different length, not orthogonal
S = rng.standard_normal((n, n - nc))                                # random (oblique) complement basis
B = np.hstack([S, P]); Bi = np.linalg.inv(B)
mean_phi = np.linalg.solve(H, b); Sig_phi = T * np.linalg.inv(H)
m_uc = Bi @ mean_phi; Sig_uc = Bi @ Sig_phi @ Bi.T
iu, ic = slice(0, n - nc), slice(n - nc, n)
Suu, Suc, Scc = Sig_uc[iu, iu], Sig_uc[iu, ic], Sig_uc[ic, ic]
A = P.T @ H @ P
cond_cov_joint = Scc - Suc.T @ np.linalg.solve(Suu, Suc)
u0 = rng.standard_normal(n - nc)
cond_mean_joint = m_uc[ic] + Suc.T @ np.linalg.solve(Suu, u0 - m_uc[iu])
cond_mean_formula = -np.linalg.solve(A, P.T @ (H @ (S @ u0) - b))
print("  |cov_joint - T A^{-1}| = %.2e ; |mean_joint - formula| = %.2e ; P^T P off-diagonal/diag = %.3f" % (
    np.abs(cond_cov_joint - T * np.linalg.inv(A)).max(), np.abs(cond_mean_joint - cond_mean_formula).max(),
    abs((P.T @ P)[0, 1]) / np.sqrt((P.T @ P)[0, 0] * (P.T @ P)[1, 1])))
# RB for a quadratic observable f = phi^T Q phi + l^T phi, exact variances
Q = rng.standard_normal((n, n)); Q = (Q + Q.T) / 2; l = rng.standard_normal(n)
Pi = np.eye(n) - P @ np.linalg.solve(A, P.T @ H)                   # E[phi | fibre] = Pi phi + P A^{-1} P^T b
r0 = P @ np.linalg.solve(A, P.T @ b)


def var_quad(Qm, lv, m, Sg):  # Var(x^T Q x + l^T x), x ~ N(m, Sg)
    return 2 * np.trace(Qm @ Sg @ Qm @ Sg) + (2 * Qm @ m + lv) @ Sg @ (2 * Qm @ m + lv)


def mean_quad(Qm, lv, m, Sg):
    return np.trace(Qm @ Sg) + m @ Qm @ m + lv @ m


Ef = mean_quad(Q, l, mean_phi, Sig_phi); Vf = var_quad(Q, l, mean_phi, Sig_phi)
# RB(phi) = (Pi phi + r0)^T Q (Pi phi + r0) + l^T (Pi phi + r0) + T tr(P^T Q P A^{-1})
Qr = Pi.T @ Q @ Pi; lr = 2 * Pi.T @ Q @ r0 + Pi.T @ l; cr = r0 @ Q @ r0 + l @ r0 + T * np.trace(P.T @ Q @ P @ np.linalg.inv(A))
Erb = mean_quad(Qr, lr, mean_phi, Sig_phi) + cr; Vrb = var_quad(Qr, lr, mean_phi, Sig_phi)
print("  quadratic f: E f = %.10f, E RB = %.10f ; Var f = %.6f, Var RB = %.6f (ratio %.3f)" % (Ef, Erb, Vf, Vrb, Vf / Vrb))
# independence of the complement: a second complement S2 gives the same RB function of phi
S2 = rng.standard_normal((n, n - nc)); B2i = np.linalg.inv(np.hstack([S2, P]))
phi = rng.multivariate_normal(mean_phi, Sig_phi, size=5)
diff = 0.0
for ph in phi:
    for Sx, Bxi in ((S, Bi), (S2, B2i)):
        u = (Bxi @ ph)[: n - nc]
        mu_c = -np.linalg.solve(A, P.T @ (H @ (Sx @ u) - b))
        fbar = Sx @ u + P @ mu_c
        val = fbar @ Q @ fbar + l @ fbar + T * np.trace(P.T @ Q @ P @ np.linalg.inv(A))
        if Sx is S:
            v1 = val
        else:
            diff = max(diff, abs(val - v1))
print("  RB value with complement W vs W': max difference over 5 draws = %.2e (depends on range(P) only)" % diff)

# ------------------------------------------------------------------ (b), (c): 2-D quartic
print("\n=== (b) quartic 2-site model E = 1/2 phi^T H phi + lam/4 sum phi_i^4, P = (1,1)/sqrt2, f = phi_1^2")
h0, k0 = 0.2, 1.0
H2 = np.array([[h0 + k0, -k0], [-k0, h0 + k0]])
Pv = np.array([1.0, 1.0]) / np.sqrt(2); Sv = np.array([1.0, -1.0]) / np.sqrt(2)  # orthogonal here; W irrelevant
g = np.linspace(-16, 16, 3201); dx = g[1] - g[0]
U_, C_ = np.meshgrid(g, g, indexing="ij")                          # phi = u*Sv + c*Pv (orthonormal => Jacobian 1)
PH1 = U_ * Sv[0] + C_ * Pv[0]; PH2 = U_ * Sv[1] + C_ * Pv[1]
f = PH1 ** 2
A2 = Pv @ H2 @ Pv
hc = float(np.linalg.eigvalsh(H2)[0])
print('  coarse stiffness h_c = P^T H P = %.3f ; dimensionless anharmonicity g_c = lam*T/h_c^2' % A2)
for lam in (0.0, 1e-4, 1e-3, 0.01, 0.1, 0.5, 2.0):
    E = 0.5 * (H2[0, 0] * PH1 ** 2 + 2 * H2[0, 1] * PH1 * PH2 + H2[1, 1] * PH2 ** 2) + lam / 4 * (PH1 ** 4 + PH2 ** 4)
    w = np.exp(-(E - E.min()) / T); Z = w.sum(); w /= Z
    Ef_true = (w * f).sum()
    pu = w.sum(axis=1)                                               # marginal of u
    # exact conditional RB
    rb_exact = (w * f).sum(axis=1) / np.maximum(pu, 1e-300)
    # Gaussian closed form from H2 (ignores the quartic)
    mu_c = -(Pv @ H2 @ Sv) * g / A2; var_c = T / A2
    # E_gauss[(u S1 + c P1)^2] = (u S1 + mu P1)^2 + var_c P1^2
    rb_gauss = (g * Sv[0] + mu_c * Pv[0]) ** 2 + var_c * Pv[0] ** 2
    Vf = (w * f ** 2).sum() - Ef_true ** 2
    m_ex = (pu * rb_exact).sum(); V_ex = (pu * rb_exact ** 2).sum() - m_ex ** 2
    m_g = (pu * rb_gauss).sum()
    print("  lam=%-6s g_c=%-7.4f: E_pi f = %.6f | exact-cond RB mean %.6f (Var ratio %6.2f) | Gaussian closed form mean %.6f, rel. bias %+.4f" % (
        lam, lam * T / A2 ** 2, Ef_true, m_ex, Vf / V_ex, m_g, (m_g - Ef_true) / Ef_true))
print("  1-D sanity (P = 1, no UV part): Gaussian closed form gives the constant T/h; quartic truth is smaller:")
for lam in (0.1, 1.0):
    x = np.linspace(-12, 12, 24001); Ex = 0.5 * 0.2 * x ** 2 + lam / 4 * x ** 4; wx = np.exp(-(Ex - Ex.min()) / T); wx /= wx.sum()
    print("    h=0.2, lam=%.1f: E_pi phi^2 = %.6f vs Gaussian T/h = %.6f" % (lam, (wx * x ** 2).sum(), T / 0.2))

print("\n=== (c) unbiased general estimators under the quartic measure (lam = 0.5)")
lam = 0.5
E = 0.5 * (H2[0, 0] * PH1 ** 2 + 2 * H2[0, 1] * PH1 * PH2 + H2[1, 1] * PH2 ** 2) + lam / 4 * (PH1 ** 4 + PH2 ** 4)
w = np.exp(-(E - E.min()) / T); w /= w.sum()
Ef_true = (w * f).sum(); Vf = (w * f ** 2).sum() - Ef_true ** 2
# exact draws from the 2-D grid law
nsamp = 20000
flat = rng.choice(w.size, size=nsamp, p=w.ravel())
iu_, ic_ = np.unravel_index(flat, w.shape)
u_s = g[iu_] + (rng.random(nsamp) - 0.5) * dx; c_s = g[ic_] + (rng.random(nsamp) - 0.5) * dx


def Efun(u, c):
    p1 = u * Sv[0] + c * Pv[0]; p2 = u * Sv[1] + c * Pv[1]
    return 0.5 * (H2[0, 0] * p1 ** 2 + 2 * H2[0, 1] * p1 * p2 + H2[1, 1] * p2 ** 2) + lam / 4 * (p1 ** 4 + p2 ** 4)


def dEdc(u, c):
    p1 = u * Sv[0] + c * Pv[0]; p2 = u * Sv[1] + c * Pv[1]
    g1 = H2[0, 0] * p1 + H2[0, 1] * p2 + lam * p1 ** 3
    g2 = H2[1, 0] * p1 + H2[1, 1] * p2 + lam * p2 ** 3
    return g1 * Pv[0] + g2 * Pv[1]


fs = (u_s * Sv[0] + c_s * Pv[0]) ** 2
# inner MALA on c | u started at the current c (conditional-invariant kernel)
K, eps = 20, 0.6
c = c_s.copy(); acc_sum = np.zeros(nsamp)
for k in range(K):
    prop = c - 0.5 * eps ** 2 * dEdc(u_s, c) / T + eps * rng.standard_normal(nsamp)
    logq_fwd = -((prop - c + 0.5 * eps ** 2 * dEdc(u_s, c) / T) ** 2) / (2 * eps ** 2)
    logq_bwd = -((c - prop + 0.5 * eps ** 2 * dEdc(u_s, prop) / T) ** 2) / (2 * eps ** 2)
    loga = -(Efun(u_s, prop) - Efun(u_s, c)) / T + logq_bwd - logq_fwd
    accept = np.log(rng.random(nsamp)) < loga
    c = np.where(accept, prop, c)
    acc_sum += (u_s * Sv[0] + c * Pv[0]) ** 2
inner = acc_sum / K
# Stein control variate: psi(c) = (beta/2) c^2 + gamma c,  A psi = T psi'' - dE/dc psi'  (zero mean under the true pi)
# choose beta, gamma by least squares on half of the samples (then evaluate on the other half)
def stein(u, c, beta, gam):
    return T * beta - dEdc(u, c) * (beta * c + gam)
half = nsamp // 2
F1 = np.vstack([T - dEdc(u_s[:half], c_s[:half]) * c_s[:half], -dEdc(u_s[:half], c_s[:half])]).T
coef, *_ = np.linalg.lstsq(F1, -(fs[:half] - fs[:half].mean()), rcond=None)
cv = fs[half:] + stein(u_s[half:], c_s[half:], coef[0], coef[1])
# Gaussian closed form at the same draws
mu_c = -(Pv @ H2 @ Sv) * u_s / A2
gclosed = (u_s * Sv[0] + mu_c * Pv[0]) ** 2 + (T / A2) * Pv[0] ** 2
se = lambda x: x.std(ddof=1) / np.sqrt(x.size)
print("  truth E_pi f = %.5f (Var f = %.4f)" % (Ef_true, Vf))
print("  plain f            : mean %.5f +- %.5f" % (fs.mean(), se(fs)))
print("  inner MALA (K=%d)  : mean %.5f +- %.5f ; Var ratio f/inner = %.2f" % (K, inner.mean(), se(inner), fs.var() / inner.var()))
print("  Stein CV (coarse)  : mean %.5f +- %.5f ; Var ratio = %.2f ; mean of Stein term on held-out half = %+.5f +- %.5f" % (
    cv.mean(), se(cv), fs[half:].var() / cv.var(), (cv - fs[half:]).mean(), se(cv - fs[half:])))
print("  Gaussian closed form: mean %.5f +- %.5f  -> bias %+.5f (%.0f standard errors)" % (
    gclosed.mean(), se(gclosed), gclosed.mean() - Ef_true, abs(gclosed.mean() - Ef_true) / se(gclosed)))

# ------------------------------------------------------------------ (d) lattice scale
print("\n=== (d) site_mass f = (1/N) sum phi_i^2 on an L=32 periodic Gaussian lattice, H = -Lap + 1/xi^2, T = 1")
L = 32; N = L * L
lap = np.zeros((N, N))
for x in range(L):
    for y in range(L):
        i = x * L + y
        for (dx_, dy_) in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            j = ((x + dx_) % L) * L + (y + dy_) % L
            lap[i, i] += 1; lap[i, j] -= 1
Qs = np.eye(N) / N
for xi in (15.0, 50.0):
    Hl = lap + np.eye(N) / xi ** 2
    Sg = np.linalg.inv(Hl)
    Vf = 2 * np.trace(Qs @ Sg @ Qs @ Sg)
    row = []
    for bs in (32, 16, 8, 4):
        nb_ = L // bs
        Pm = np.zeros((N, nb_ * nb_))
        for x in range(L):
            for y in range(L):
                Pm[x * L + y, (x // bs) * nb_ + (y // bs)] = 1.0
        Am = Pm.T @ Hl @ Pm
        Pim = np.eye(N) - Pm @ np.linalg.solve(Am, Pm.T @ Hl)
        Qr = Pim.T @ Qs @ Pim
        Vrb = 2 * np.trace(Qr @ Sg @ Qr @ Sg)
        row.append("Nc=%d: %.1fx" % (nb_ * nb_, Vf / Vrb))
    evl, evc = np.linalg.eigh(Hl)
    for ncs in (1, 16):
        Pm = evc[:, :ncs]
        Am = Pm.T @ Hl @ Pm
        Pim = np.eye(N) - Pm @ np.linalg.solve(Am, Pm.T @ Hl)
        Qr = Pim.T @ Qs @ Pim
        row.append("spectral Nc=%d: %.1fx" % (ncs, Vf / (2 * np.trace(Qr @ Sg @ Qr @ Sg))))
    f0 = np.zeros((N, N)); f0[0, 0] = 1.0                          # single-site observable phi_0^2
    Vf0 = 2 * np.trace(f0 @ Sg @ f0 @ Sg)
    Pm = evc[:, :16]; Am = Pm.T @ Hl @ Pm; Pim = np.eye(N) - Pm @ np.linalg.solve(Am, Pm.T @ Hl); Qr = Pim.T @ f0 @ Pim
    row.append("[single-site phi_0^2, spectral Nc=16: %.1fx]" % (Vf0 / (2 * np.trace(Qr @ Sg @ Qr @ Sg))))
    print("  xi=%4.0f: Var(f) = %.4e ; block-constant coarse spaces -> variance reduction %s" % (xi, Vf, ", ".join(row)))
