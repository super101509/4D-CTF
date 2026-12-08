"""Chapter 7, section 7.2: exact dissipation identity, no imaginary-axis eigenvalues, J != 0.

Toy model: t7_toy.Toy (two sectors, periodic 4x4 grid, d=3, gauge links, gate, gyroscope).
Checks
  D1  ||G+G^T||, and dL/dt = -v'Gam v - eta_q|dE/dq|^2 - eta_U|grad_U E|^2 along the vector field
  D2  an equilibrium (local minimum) by Riemannian Armijo descent + Newton polish; the same point is an
      equilibrium for every gyroscopic scale s (kappa, Omega multiplied by s)
  D3  linearisation A: eigenvalues for s in {0,1,10,100}, at the minimum and at the saddle (phi=0,q=0,U=I);
      Lyapunov identity A^T S + S A = -2 C^T C
  D4  J != 0 (q, U frozen): constant J -> L_J = L - J.phi monotone; periodic J -> periodic steady state;
      state feedback J = k v -> eigenvalue crossing of the imaginary axis (Hopf-type) at k_c
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # no __pycache__ next to the scripts or in the cwd
import numpy as np
from t7_toy import Toy, hat3, vee3, expm_so3, skewb


def field(T, st, J=None):
    gphi, gq, GUc, GUm = T.grad(st["phi"], st["q"], st["Uc"], st["Um"])
    v = st["v"]
    f = -gphi - T.gam * v + T.G_apply(v, st["Uc"], st["Um"])
    if J is not None:
        f = f + J
    Oc = skewb(np.swapaxes(st["Uc"], 1, 2) @ GUc)
    Om = skewb(np.swapaxes(st["Um"], 1, 2) @ GUm)
    P = T.P
    return dict(phi=v, v=f / T.mass, q=-P["eta_q"] * gq, Xc=-P["eta_U"] * Oc, Xm=-P["eta_U"] * Om), (gq, Oc, Om)


def move(st, f, s):
    return dict(phi=st["phi"] + s * f["phi"], v=st["v"] + s * f["v"], q=st["q"] + s * f["q"],
                Uc=st["Uc"] @ expm_so3(s * f["Xc"]), Um=st["Um"] @ expm_so3(s * f["Xm"]))


def lyap(T, st):
    return T.lyap(st)


# ---------------------------------------------------------------- local coordinates
def unpack(T, y, base):
    n1 = 2 * T.n * T.d
    ne = T.ne
    o = 0
    phi = y[o:o + n1]; o += n1
    v = y[o:o + n1]; o += n1
    q = y[o:o + ne]; o += ne
    wc = y[o:o + 3 * ne].reshape(ne, 3); o += 3 * ne
    wm = y[o:o + 3 * ne].reshape(ne, 3)
    return dict(phi=phi, v=v, q=q, Uc=base["Uc"] @ expm_so3(hat3(wc)), Um=base["Um"] @ expm_so3(hat3(wm)))


def pack_field(f):
    return np.concatenate([f["phi"], f["v"], f["q"], vee3(f["Xc"]).ravel(), vee3(f["Xm"]).ravel()])


def dL_dy(T, st):
    gphi, gq, GUc, GUm = T.grad(st["phi"], st["q"], st["Uc"], st["Um"])
    Oc = skewb(np.swapaxes(st["Uc"], 1, 2) @ GUc)
    Om = skewb(np.swapaxes(st["Um"], 1, 2) @ GUm)
    return np.concatenate([gphi, T.mass * st["v"], gq, 2 * vee3(Oc).ravel(), 2 * vee3(Om).ravel()])


def jac(fun, y0, eps=1e-6):
    f0 = fun(y0)
    Jm = np.empty((f0.size, y0.size))
    for k in range(y0.size):
        e = np.zeros_like(y0)
        e[k] = eps
        Jm[:, k] = (fun(y0 + e) - fun(y0 - e)) / (2 * eps)
    return Jm


def ydim(T):
    return 4 * T.n * T.d + T.ne + 6 * T.ne


# ---------------------------------------------------------------- equilibrium search
def descend(T, st, tol=1e-7, maxit=40000):
    phi, q, Uc, Um = st["phi"].copy(), st["q"].copy(), st["Uc"].copy(), st["Um"].copy()
    E = T.energy(phi, q, Uc, Um)
    tau = 0.05
    for it in range(maxit):
        gphi, gq, GUc, GUm = T.grad(phi, q, Uc, Um)
        Oc = skewb(np.swapaxes(Uc, 1, 2) @ GUc)
        Om = skewb(np.swapaxes(Um, 1, 2) @ GUm)
        g2 = gphi @ gphi + gq @ gq + np.sum(Oc * Oc) + np.sum(Om * Om)
        if np.sqrt(g2) < tol:
            break
        while True:
            c = (phi - tau * gphi, q - tau * gq, Uc @ expm_so3(-tau * Oc), Um @ expm_so3(-tau * Om))
            Ec = T.energy(*c)
            if Ec <= E - 1e-4 * tau * g2:
                phi, q, Uc, Um = c
                E = Ec
                tau *= 1.25
                break
            tau *= 0.5
    return dict(phi=phi, v=np.zeros_like(phi), q=q, Uc=Uc, Um=Um), it, np.sqrt(g2)


def newton_polish(T, st, steps=4):
    """Newton on the gradient map in local coordinates (min-norm steps handle gauge zero modes)."""
    n1 = 2 * T.n * T.d
    for _ in range(steps):
        base = st

        def gfun(x):
            y = np.concatenate([x[:n1], np.zeros(n1), x[n1:]])
            s2 = unpack(T, y, base)
            g = dL_dy(T, s2)
            return np.concatenate([g[:n1], g[2 * n1:]])

        x0 = np.zeros(ydim(T) - n1)
        x0[:n1] = st["phi"]
        x0[n1:n1 + T.ne] = st["q"]
        H = jac(gfun, x0, 1e-6)
        g = gfun(x0)
        dx = np.linalg.lstsq(H, -g, rcond=1e-9)[0]
        y = np.concatenate([x0[:n1] + dx[:n1], np.zeros(n1), x0[n1:] + dx[n1:]])
        st = unpack(T, y, base)
    gfin = dL_dy(T, st)
    return st, np.linalg.norm(np.concatenate([gfin[:n1], gfin[2 * n1:]]))


def scaled(T, s, base_gyro):
    T.kap_c, T.kap_m, T.Om_c, T.Om_m = [s * a for a in base_gyro]


def eig_report(T, st, label):
    y0 = np.zeros(ydim(T))
    n1 = 2 * T.n * T.d
    y0[:n1] = st["phi"]
    y0[n1:2 * n1] = st["v"]
    y0[2 * n1:2 * n1 + T.ne] = st["q"]
    base = dict(Uc=st["Uc"], Um=st["Um"])
    F = lambda y: pack_field(field(T, unpack(T, y, base))[0])
    A = jac(F, y0)
    lam = np.linalg.eigvals(A)
    scale = np.abs(lam).max()
    z = np.abs(lam) < 1e-6 * scale
    nz = ~z
    near_axis = nz & (np.abs(lam.real) < 1e-6 * scale)
    rep = dict(n=lam.size, nzero=int(z.sum()), maxre=lam.real[nz].max(), minabsre=np.abs(lam.real[nz]).min(),
               n_unstable=int((lam.real[nz] > 1e-8 * scale).sum()), n_near_axis=int(near_axis.sum()),
               max_im=np.abs(lam.imag).max(), scale=scale)
    # Lyapunov identity A^T S + S A = -2 C^T C
    S = jac(lambda y: dL_dy(T, unpack(T, y, base)), y0)
    S = 0.5 * (S + S.T)
    P = T.P
    D = np.zeros_like(S)
    iv = np.arange(n1, 2 * n1)
    D[iv, iv] = T.gam
    Sq = S[2 * n1:2 * n1 + T.ne]
    Sw = S[2 * n1 + T.ne:]
    CtC = D + P["eta_q"] * Sq.T @ Sq + 0.5 * P["eta_U"] * Sw.T @ Sw
    R = A.T @ S + S @ A + 2 * CtC
    rep["lyap_res"] = np.abs(R).max() / max(np.abs(CtC).max(), 1e-300)
    print(f"  {label}: dim {rep['n']}, |lambda|max {scale:.3g}; zero eigenvalues {rep['nzero']};"
          f" nonzero: max Re {rep['maxre']:+.4e}, min|Re| {rep['minabsre']:.4e}, #Re>0 {rep['n_unstable']},"
          f" #(|Re|<1e-6 scale) {rep['n_near_axis']}; max|Im| {rep['max_im']:.3g};"
          f" Lyapunov-identity rel. residual {rep['lyap_res']:.1e}")
    return A, rep


def rk4_mech(T, st, h, nsteps, Jfun, observer):
    """RK4 on (phi, v) with q, U frozen; Jfun(t, phi, v) external force."""
    Uc, Um, q = st["Uc"], st["Um"], st["q"]
    phi, v = st["phi"].copy(), st["v"].copy()

    def f(t, ph, vv):
        g = T.grad_phi(ph, q, Uc, Um)
        return vv, (-g - T.gam * vv + T.G_apply(vv, Uc, Um) + Jfun(t, ph, vv)) / T.mass

    t = 0.0
    for k in range(nsteps):
        observer(t, phi, v)
        a1, b1 = f(t, phi, v)
        a2, b2 = f(t + h / 2, phi + h / 2 * a1, v + h / 2 * b1)
        a3, b3 = f(t + h / 2, phi + h / 2 * a2, v + h / 2 * b2)
        a4, b4 = f(t + h, phi + h * a3, v + h * b3)
        phi = phi + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
        v = v + h / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
        t += h
    observer(t, phi, v)
    return phi, v


def main():
    t0 = time.time()
    T = Toy(L=4, d=3, seed=0)
    base_gyro = (T.kap_c.copy(), T.kap_m.copy(), T.Om_c.copy(), T.Om_m.copy())
    print("=== D1: skew-symmetry of G(U) and the dissipation identity along the vector field ===")
    for s in (0.0, 1.0, 10.0, 100.0):
        scaled(T, s, base_gyro)
        worst = 0.0
        skewerr = 0.0
        for seed in range(5):
            st = T.random_state(seed=100 + seed)
            G = T.G_dense(st["Uc"], st["Um"])
            skewerr = max(skewerr, np.abs(G + G.T).max())
            f, (gq, Oc, Om) = field(T, st)
            P = T.P
            formula = -np.sum(T.gam * st["v"] ** 2) - P["eta_q"] * gq @ gq - P["eta_U"] * (np.sum(Oc ** 2) + np.sum(Om ** 2))
            hs = 1e-5
            fd = (lyap(T, move(st, f, hs)) - lyap(T, move(st, f, -hs))) / (2 * hs)
            worst = max(worst, abs(fd - formula) / abs(formula))
        print(f"  gyro scale s={s:6.1f}: max ||G+G^T|| = {skewerr:.1e}; max rel.err |dL/dt(FD) - formula| = {worst:.2e}"
              f" over 5 random states (formula independent of s)")
    scaled(T, 1.0, base_gyro)

    print("=== D2: equilibrium (local minimum of E) ===")
    st0 = T.random_state(seed=7)
    st0["phi"] *= 0.5
    eq, its, gn = descend(T, st0)
    eq, gn2 = newton_polish(T, eq)
    eq["v"] = np.zeros_like(eq["phi"])
    print(f"  Armijo descent: {its} iterations, |grad E| = {gn:.2e}; after Newton polish |grad E| = {gn2:.2e};"
          f" E* = {T.energy(eq['phi'], eq['q'], eq['Uc'], eq['Um']):.10f}")
    for s in (0.0, 1.0, 100.0):
        scaled(T, s, base_gyro)
        f, _ = field(T, eq)
        print(f"  s={s:6.1f}: |vector field at x*| = {np.linalg.norm(pack_field(f)):.2e}  (equilibria independent of G)")

    print("=== D3: linearisation at the minimum and at the saddle (phi=0, q=logit p0=0, U=I) ===")
    sad = dict(phi=np.zeros_like(eq["phi"]), v=np.zeros_like(eq["phi"]), q=np.zeros(T.ne),
               Uc=np.tile(np.eye(3), (T.ne, 1, 1)), Um=np.tile(np.eye(3), (T.ne, 1, 1)))
    reps = {}
    for s in (0.0, 1.0, 10.0, 100.0):
        scaled(T, s, base_gyro)
        f, _ = field(T, sad)
        print(f" gyro scale s={s}: |field at saddle| = {np.linalg.norm(pack_field(f)):.1e}")
        _, reps[("min", s)] = eig_report(T, eq, "minimum")
        _, reps[("sad", s)] = eig_report(T, sad, "saddle ")

    print("=== D4: J != 0 (q, U frozen at the minimum; RK4, h = 0.01) ===")
    scaled(T, 1.0, base_gyro)
    rng = np.random.default_rng(11)
    N = eq["phi"].size
    start = dict(eq)
    start["phi"] = eq["phi"] + 0.3 * rng.standard_normal(N)
    start["v"] = 0.3 * rng.standard_normal(N)
    J0 = 0.5 * rng.standard_normal(N)
    rec = []
    obs = lambda t, ph, vv: rec.append((t, 0.5 * np.sum(T.mass * vv * vv) + T.energy(ph, eq["q"], eq["Uc"], eq["Um"]), J0 @ ph))
    rk4_mech(T, start, 0.01, 6000, lambda t, ph, vv: J0, obs)
    Ls = np.array([r[1] for r in rec])
    LJ = Ls - np.array([r[2] for r in rec])
    print(f"  constant J (|J| = {np.linalg.norm(J0):.3f}): max per-step change of L_J = L - J.phi = {np.max(np.diff(LJ)):.2e}"
          f" (< 0: L_J decreases at every step); L itself increases in {int(np.sum(np.diff(Ls) > 1e-9))} of {len(Ls) - 1} steps,"
          f" max increase {np.max(np.diff(Ls)):.3e}")
    om = 1.3
    Tp = 2 * np.pi / om
    nper = 400
    h = Tp / nper
    for amp in (0.05, 1.0):
        strobe = []
        rec2 = []

        def obs2(t, ph, vv):
            k = int(round(t / h))
            rec2.append(0.5 * np.sum(T.mass * vv * vv) + T.energy(ph, eq["q"], eq["Uc"], eq["Um"]))
            if k % nper == 0:
                strobe.append(np.concatenate([ph, vv]))

        rk4_mech(T, start, h, nper * 120, lambda t, ph, vv: amp * J0 * np.cos(om * t), obs2)
        d = [np.linalg.norm(strobe[i + 1] - strobe[i]) for i in range(len(strobe) - 1)]
        L2 = np.array(rec2[-nper - 1:])
        print(f"  periodic J = {amp} J0 cos({om} t): stroboscopic |x(t+T)-x(t)| after 10/60/119 periods ="
              f" {d[9]:.2e} / {d[59]:.2e} / {d[-1]:.2e}; over the last period L ranges in [{L2.min():.6f}, {L2.max():.6f}]")
    # state feedback J = k v: eigenvalue crossing of the full linearisation at the minimum
    y0 = np.zeros(ydim(T))
    n1 = N
    y0[:n1] = eq["phi"]
    y0[2 * n1:2 * n1 + T.ne] = eq["q"]
    base = dict(Uc=eq["Uc"], Um=eq["Um"])
    A = jac(lambda y: pack_field(field(T, unpack(T, y, base))[0]), y0)

    def maxre(k, sites=None):
        Ak = A.copy()
        iv = np.arange(n1, 2 * n1) if sites is None else n1 + np.asarray(sites)
        Ak[iv, iv] += k / T.mass[iv - n1]
        lam = np.linalg.eigvals(Ak)
        sc = np.abs(lam).max()
        lam = lam[np.abs(lam) > 1e-6 * sc]
        i = np.argmax(lam.real)
        return lam.real[i], lam[i]

    for lab, sites in (("all velocity components", None), ("one comp site (3 components)", [0, 1, 2]),
                       ("one mem site (3 components)", [N // 2, N // 2 + 1, N // 2 + 2])):
        lo, hi = 0.0, 0.5
        while maxre(hi, sites)[0] < 0:
            hi *= 2
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if maxre(mid, sites)[0] < 0:
                lo = mid
            else:
                hi = mid
        lamc = maxre(hi, sites)[1]
        print(f"  feedback J = k v on {lab}: first crossing at k_c = {hi:.6f}; crossing eigenvalue"
              f" {lamc.real:+.2e} {lamc.imag:+.4f} i")
    print(f"runtime {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
