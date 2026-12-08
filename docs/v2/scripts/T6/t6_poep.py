"""T6 / Echo PO-EP (v1.1 Thm 6.12, App. C.10; v2.0 §8 last row).
System  M x'' + (Gam - G) x' + grad E(x; theta) = J(t),  T-periodic forcing, Fourier collocation (N points).
 1. exact periodic adjoint gradient vs finite differences; echo nudging (G -> -G, +Gam, J_echo = J(T-t) + 2 Gam xdot_rev)
    reproduces it; naive passive nudging is biased.
 2. monodromy identity Phi_echo(T) = (R J)^{-T} Phi(T)^T (R J)^T (J = Lagrange concomitant), Floquet spectra.
 3. high-Q law RelErr_naive = C_PO/Q + O(Q^-2): C_PO for several systems (system dependent, can be 0 or huge).
 4. 'unconditional' stability: basins of the echo orbit in a bistable Duffing oscillator (local vs global).
"""
import numpy as np

rng = np.random.default_rng(7)


def fmats(N, T):
    w = 2 * np.pi / T
    k = np.fft.fftfreq(N, 1.0 / N)
    k1 = k.copy(); k1[N // 2] = 0.0
    F = np.fft.fft(np.eye(N), axis=0)
    D1 = np.real(np.fft.ifft((1j * w * k1)[:, None] * F, axis=0))
    D2 = np.real(np.fft.ifft((-(w * k) ** 2)[:, None] * F, axis=0))
    return D1, D2, k, k1, w


class Sys:
    """E(x) = sum_a k_a x_a^2/2 + a |x|^4/4 + c x_1 x_2 (n = 2);  theta = (k_1..k_n, a, c)."""

    def __init__(s, n, gam, g, th, Jf, yf, T=2 * np.pi, N=128):
        s.n, s.T, s.N = n, T, N
        s.M = np.eye(n)
        s.Gam = gam * np.eye(n)
        s.G = np.zeros((n, n)) if n == 1 else g * np.array([[0.0, 1.0], [-1.0, 0.0]])
        s.th = np.array(th, float)
        s.Jf, s.yf = Jf, yf
        s.D1, s.D2, s.k, s.k1, s.w = fmats(N, T)
        s.t = np.arange(N) * T / N
        s.rev = (-np.arange(N)) % N

    def gradE(s, X, th):
        kk, a, c = th[:s.n], th[s.n], th[s.n + 1]
        g = kk * X + a * np.sum(X * X, 1, keepdims=True) * X
        return g + c * X[:, ::-1] if s.n == 2 else g

    def hess(s, x, th):
        kk, a, c = th[:s.n], th[s.n], th[s.n + 1]
        H = np.diag(kk) + a * ((x @ x) * np.eye(s.n) + 2 * np.outer(x, x))
        return H + c * np.array([[0.0, 1.0], [1.0, 0.0]]) if s.n == 2 else H

    def dth_gradE(s, X):
        out = []
        for i in range(s.n):
            Z = np.zeros_like(X); Z[:, i] = X[:, i]; out.append(Z)
        out.append(np.sum(X * X, 1, keepdims=True) * X)
        out.append(X[:, ::-1].copy() if s.n == 2 else np.zeros_like(X))
        return np.array(out)

    def dth_E(s, X):
        out = [0.5 * X[:, i] ** 2 for i in range(s.n)]
        out.append(0.25 * np.sum(X * X, 1) ** 2)
        out.append(X[:, 0] * X[:, 1] if s.n == 2 else np.zeros(len(X)))
        return np.array(out)

    def orbit(s, th, C, Jv, beta=0.0, Yv=None, X0=None):
        N, n = s.N, s.n
        L0 = np.kron(s.D2, s.M) + np.kron(s.D1, C)
        X = np.zeros((N, n)) if X0 is None else X0.copy()
        for it in range(200):
            R = L0 @ X.ravel() + s.gradE(X, th).ravel() - Jv.ravel()
            if beta:
                R += beta * (X - Yv).ravel()
            Jac = L0.copy()
            for j in range(N):
                Jac[j * n:(j + 1) * n, j * n:(j + 1) * n] += s.hess(X[j], th) + beta * np.eye(n)
            dX = np.linalg.solve(Jac, R).reshape(N, n)
            X -= dX
            if np.max(np.abs(dX)) < 1e-13:
                break
        return X, Jac, np.max(np.abs(R))

    def loss(s, X, Yv):
        return np.mean(0.5 * np.sum((X - Yv) ** 2, 1))

    def setup(s, th=None, X0=None):
        th = s.th if th is None else th
        Jv = np.array([s.Jf(t) for t in s.t]); Yv = np.array([s.yf(t) for t in s.t])
        X, Jac, res = s.orbit(th, s.Gam - s.G, Jv, X0=X0)
        return X, Jac, Jv, Yv, res

    def grads(s, X, Jac, Yv):
        N, n = s.N, s.n
        r = -(X - Yv).ravel()
        lam = np.linalg.solve(Jac.T, r).reshape(N, n)
        lamn = np.linalg.solve(Jac, r).reshape(N, n)
        dG = s.dth_gradE(X)
        return np.einsum('pjn,jn->p', dG, lam) / N, np.einsum('pjn,jn->p', dG, lamn) / N

    def interp(s, X, times, deriv=False):
        c = np.fft.fft(X, axis=0) / s.N
        E = np.exp(1j * s.w * np.outer(times, s.k))
        if deriv:
            return np.real((E * (1j * s.w * s.k1)) @ c)
        return np.real(E @ c)

    def monodromy(s, X, th, C, reverse=False, nsteps=4096):
        n, h = s.n, s.T / nsteps
        tt = np.arange(2 * nsteps + 1) * h / 2
        xs = s.interp(X, (s.T - tt) if reverse else tt)
        As = [np.block([[np.zeros((n, n)), np.eye(n)], [-s.hess(x, th), -C]]) for x in xs]
        Y = np.eye(2 * n)
        for i in range(nsteps):
            A0, A1, A2 = As[2 * i], As[2 * i + 1], As[2 * i + 2]
            k1 = A0 @ Y; k2 = A1 @ (Y + h / 2 * k1); k3 = A1 @ (Y + h / 2 * k2); k4 = A2 @ (Y + h * k3)
            Y = Y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        return Y


def echo_parts(S, X, Jv, Yv):
    Xr = X[S.rev]
    Xr_dot = S.D1 @ Xr
    Jr = Jv[S.rev] + 2 * Xr_dot @ S.Gam.T
    return Xr, Xr_dot, Jr, Yv[S.rev]


# ---------------- systems ----------------
cosJ = lambda t: np.array([np.cos(t)])
ytgt1 = lambda t: np.array([0.3 * np.sin(t) + 0.1 * np.cos(2 * t)])
systems = {
    "A lin k=2, target with quadrature": lambda gam: Sys(1, gam, 0, [2.0, 0.0, 0.0], cosJ, ytgt1),
    "B lin k=2, in-phase target": lambda gam: Sys(1, gam, 0, [2.0, 0.0, 0.0], cosJ, lambda t: np.array([0.3 * np.cos(t)])),
    "C lin k=0.25 (below drive)": lambda gam: Sys(1, gam, 0, [0.25, 0.0, 0.0], cosJ, ytgt1),
    "D Duffing k=2,a=0.5": lambda gam: Sys(1, gam, 0, [2.0, 0.5, 0.0], lambda t: np.array([np.cos(t) + 0.3 * np.sin(2 * t)]), ytgt1),
    "E 2-DOF gyro Duffing": lambda gam: Sys(2, gam, 0.5, [2.0, 3.0, 0.3, 0.2],
                                          lambda t: np.array([np.cos(t), 0.5 * np.sin(2 * t)]),
                                          lambda t: np.array([0.2 * np.sin(t), 0.1 * np.cos(t)])),
    "F lin k=1.1 (near resonance)": lambda gam: Sys(1, gam, 0, [1.1, 0.0, 0.0], cosJ, ytgt1),
    "G lin k=2, target 0.95cos+0.3sin": lambda gam: Sys(1, gam, 0, [2.0, 0.0, 0.0], cosJ,
                                                     lambda t: np.array([0.95 * np.cos(t) + 0.3 * np.sin(t)])),
    "H lin k=2, target cos+0.3sin": lambda gam: Sys(1, gam, 0, [2.0, 0.0, 0.0], cosJ,
                                                 lambda t: np.array([np.cos(t) + 0.3 * np.sin(t)])),
}

print("=== 1. gradient identities, system E (2-DOF gyroscopic Duffing), Q = 3 (gamma = 1/3), N = 128")
S = systems["E 2-DOF gyro Duffing"](1 / 3)
X, Jac, Jv, Yv, res = S.setup()
g, gn = S.grads(X, Jac, Yv)
h = 1e-5; gfd = []
for i in range(len(S.th)):
    tp, tm = S.th.copy(), S.th.copy(); tp[i] += h; tm[i] -= h
    Lp = S.loss(S.setup(tp, X)[0], Yv); Lm = S.loss(S.setup(tm, X)[0], Yv)
    gfd.append((Lp - Lm) / (2 * h))
gfd = np.array(gfd)
print("  collocation residual %.1e | adjoint grad %s" % (res, np.round(g, 6)))
print("  finite-difference grad %s | rel. diff %.1e" % (np.round(gfd, 6), np.linalg.norm(g - gfd) / np.linalg.norm(gfd)))
Xr, Xr_dot, Jr, Yr = echo_parts(S, X, Jv, Yv)
Xe0, _, r0 = S.orbit(S.th, S.Gam + S.G, Jr, X0=Xr)
print("  echo ODE at beta = 0: periodic solution = x_rev, max|x_echo - x_rev| = %.1e (Newton residual %.1e)" % (np.max(np.abs(Xe0 - Xr)), r0))
for beta in (1e-2, 1e-3):
    Ap = np.mean(S.dth_E(S.orbit(S.th, S.Gam + S.G, Jr, beta, Yr, Xr)[0]), 1)
    Am = np.mean(S.dth_E(S.orbit(S.th, S.Gam + S.G, Jr, -beta, Yr, Xr)[0]), 1)
    ge = (Ap - Am) / (2 * beta)
    Bp = np.mean(S.dth_E(S.orbit(S.th, S.Gam - S.G, Jv, beta, Yv, X)[0]), 1)
    Bm = np.mean(S.dth_E(S.orbit(S.th, S.Gam - S.G, Jv, -beta, Yv, X)[0]), 1)
    gnn = (Bp - Bm) / (2 * beta)
    print("  beta=%.0e: echo-nudged rel. err %.2e | naive passive nudged rel. err %.3f (linear-response naive %.3f)" % (
        beta, np.linalg.norm(ge - g) / np.linalg.norm(g), np.linalg.norm(gnn - g) / np.linalg.norm(g),
        np.linalg.norm(gn - g) / np.linalg.norm(g)))
S0 = systems["E 2-DOF gyro Duffing"](0.0)
X0_, Jac0, _, Yv0, _ = S0.setup(X0=X)
g0, gn0 = S0.grads(X0_, Jac0, Yv0)
print("  Gam = 0 (conservative gyroscopic): |g_naive - g| / |g| = %.1e (D^dagger = D)" % (np.linalg.norm(gn0 - g0) / np.linalg.norm(g0)))

print("\n=== 2. monodromy similarity and Floquet spectra (system E, Q = 3)")
C = S.Gam - S.G
Phi = S.monodromy(X, S.th, C)
Phie = S.monodromy(X, S.th, S.Gam + S.G, reverse=True)
n = S.n
JL = np.block([[S.Gam - S.G, S.M], [-S.M, np.zeros((n, n))]])
R = np.diag([1.0] * n + [-1.0] * n)
RJ = R @ JL
pred = np.linalg.inv(RJ).T @ Phi.T @ RJ.T
ev = np.sort_complex(np.linalg.eigvals(Phi)); eve = np.sort_complex(np.linalg.eigvals(Phie))
print("  |Phi_echo - (RJ)^-T Phi^T (RJ)^T| / |Phi_echo| = %.1e" % (np.linalg.norm(Phie - pred) / np.linalg.norm(Phie)))
print("  Floquet multipliers original %s" % np.round(ev, 6))
print("  Floquet multipliers echo     %s  (max |rho| = %.4f)" % (np.round(eve, 6), np.max(np.abs(ev))))
print("  det Phi = %.6e vs exp(-tr(M^-1 C) T) = %.6e" % (np.linalg.det(Phi).real, np.exp(-np.trace(C) * S.T)))

print("\n=== 3. high-Q law: Q * RelErr_naive(Q), Q = omega_0 m / gamma, omega_0 = 1")
Qs = [1, 3, 10, 30, 100, 300, 1000, 10000]
for name, mk in systems.items():
    Xp, row = None, []
    for Q in Qs:
        Sq = mk(1.0 / Q)
        Xq, Jq, _, Yq, rq = Sq.setup(X0=Xp)
        Xp = Xq
        gq, gnq = Sq.grads(Xq, Jq, Yq)
        row.append(Q * np.linalg.norm(gnq - gq) / np.linalg.norm(gq))
    print("  %-34s Q*RelErr: %s" % (name, " ".join("%.4g" % v for v in row)))
print("  (1-DOF linear, theta = k: RelErr = 2 gamma |Im Y| / |1 - Delta Re Y| + ..., i.e. A,C,F: C = 0.6 for every detuning;")
print("   B: C = 0; G: C = 0.6/0.05 = 12; H: gradient itself is O(1/Q) -> Q*RelErr grows ~ Q, relative error does not vanish)")
from scipy.optimize import brentq
print("  stationary-point displacement (1-DOF linear, theta = k, target cos t + 0.3 sin t):")
for Q in (10, 100, 1000, 10000):
    def gpair(kk):
        Sq = Sys(1, 1.0 / Q, 0, [kk, 0.0, 0.0], cosJ, lambda t: np.array([np.cos(t) + 0.3 * np.sin(t)]), N=32)
        Xq, Jq, _, Yq, _ = Sq.setup()
        return Sq.grads(Xq, Jq, Yq)
    ks = brentq(lambda kk: gpair(kk)[0][0], 1.5, 3.0, xtol=1e-14)
    kn = brentq(lambda kk: gpair(kk)[1][0], 1.5, 3.0, xtol=1e-14)
    print("    Q=%6d: true stationary k* = %.8f | naive fixed point k_n = %.8f | Q*|k_n - k*| = %.4f" % (Q, ks, kn, Q * abs(kn - ks)))

print("\n=== 4. bistable Duffing x'' + 0.1 x' + x + x^3 = 0.3 cos(1.4 t): basins of original orbits vs echo orbits")
T = 2 * np.pi / 1.4
SD = Sys(1, 0.1, 0, [1.0, 1.0, 0.0], lambda t: np.array([0.3 * np.cos(1.4 * t)]), lambda t: np.array([0.0]), T=T, N=128)
nst = 256; hh = T / nst
tt = np.arange(2 * nst + 1) * hh / 2


def integrate(x, v, force, periods, record=False):
    rec = []
    acc = lambda xx, vv, ff: -0.1 * vv - xx - xx ** 3 + ff
    for p in range(periods):
        for i in range(nst):
            if record and p == periods - 1 and i % 2 == 0:
                rec.append(x.copy())
            f0, f1, f2 = force[2 * i], force[2 * i + 1], force[2 * i + 2]
            k1x, k1v = v, acc(x, v, f0)
            k2x, k2v = v + hh / 2 * k1v, acc(x + hh / 2 * k1x, v + hh / 2 * k1v, f1)
            k3x, k3v = v + hh / 2 * k2v, acc(x + hh / 2 * k2x, v + hh / 2 * k2v, f1)
            k4x, k4v = v + hh * k3v, acc(x + hh * k3x, v + hh * k3v, f2)
            x = x + hh / 6 * (k1x + 2 * k2x + 2 * k3x + k4x)
            v = v + hh / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
    return x, v, rec


F0 = 0.3 * np.cos(1.4 * tt)
branches = {}
for ic in ((0.0, 0.0), (2.5, 0.0), (-2.5, 0.0), (0.0, 2.5), (1.5, -1.5)):
    x, v, rec = integrate(np.array([ic[0]]), np.array([ic[1]]), F0[:, None], 120, record=True)
    Xb, Jb, Jvb, Yvb, rb = SD.setup(X0=np.array(rec))
    amp = np.max(np.abs(Xb))
    if all(abs(amp - a2) > 1e-3 for a2 in branches):
        Phi_b = SD.monodromy(Xb, SD.th, SD.Gam - SD.G)
        Phie_b = SD.monodromy(Xb, SD.th, SD.Gam + SD.G, reverse=True)
        branches[amp] = Xb
        print("  stable orbit amplitude %.4f (from IC %s): collocation residual %.1e, Floquet |rho| original %s, echo %s" % (
            amp, ic, rb, np.round(np.sort(np.abs(np.linalg.eigvals(Phi_b))), 4), np.round(np.sort(np.abs(np.linalg.eigvals(Phie_b))), 4)))

g1 = np.linspace(-3, 3, 25)
x0 = np.repeat(g1, 25); v0 = np.tile(g1, 25)
xo, vo, _ = integrate(x0.copy(), v0.copy(), F0[:, None] * np.ones((1, x0.size)), 100)
for amp, Xb in sorted(branches.items()):
    xb0 = SD.interp(Xb, np.array([0.0]))[0, 0]; vb0 = SD.interp(Xb, np.array([0.0]), True)[0, 0]
    frac_o = np.mean(np.hypot(xo - xb0, vo - vb0) < 1e-3)
    xdot_rev = -SD.interp(Xb, (T - tt) % T, True)[:, 0]
    Fe = 0.3 * np.cos(1.4 * (T - tt)) + 2 * 0.1 * xdot_rev
    xe, ve, _ = integrate(x0.copy(), v0.copy(), Fe[:, None] * np.ones((1, x0.size)), 100)
    xr0, vr0 = xb0, -vb0                      # x_rev(0) = x*(T) = x*(0), xdot_rev(0) = -xdot*(0)
    d_e = np.hypot(xe - xr0, ve - vr0)
    frac_e = np.mean(d_e < 1e-3)
    other = np.unique(np.round(np.stack([xe[d_e >= 1e-3], ve[d_e >= 1e-3]], 1), 2), axis=0)
    print("  orbit amp %.4f: basin fraction (625 ICs in [-3,3]^2) original %.3f | echo system -> x_rev %.3f ; other echo end-states (phase 0) %s" % (
        amp, frac_o, frac_e, other[:4].tolist()))
