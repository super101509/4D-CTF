"""Chapter 7, section 7.3 (E25): discrete-time update maps with L_{n+1} <= L_n (J = 0).

Schemes on the toy model t7_toy.Toy:
  DG-Lie  : C-step (Armijo on (q,U), retraction exp | T2+NS) + Gonzalez discrete-gradient mechanical step with
            implicit-midpoint gyroscope; accept test h*vbar.r <= (1-theta) h*vbar.Gam.vbar  (monotone for every h);
            on rejection the step is halved recursively, and at depth D_max = 6 the M-part is the identity
  RDKD    : explicit: exact edge-split gyro rotation R, exact damping D, kick K, drift D, C-step;
            monotone for h <= h* = min(h0, nu_min/l_M, 1/sqrt(2 l_M)) (needs M_i = m_i I and orthogonal U;
            l_M here is sampled along the DG trajectory, not a certified bound)
  STR-C   : v1.1 Strang splitting C O R_G B D B R_G O C with global Cayley R_G (one linear solve per R_G)
  STR-X   : same with symmetric explicit edge-split rotations (no solve)
Prints: residual identity check, monotonicity counts, energy-error orders (Gam = 0), per-step cost.
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # no __pycache__ next to the scripts or in the cwd
import numpy as np
from t7_toy import Toy, expm_so3, skewb

CNT = dict(E=0, g=0, solve=0, hess=0)


def En(T, phi, q, Uc, Um):
    CNT["E"] += 1
    return T.energy(phi, q, Uc, Um)


def Gphi(T, phi, q, Uc, Um):
    CNT["g"] += 1
    return T.grad_phi(phi, q, Uc, Um)


def L_of(T, st):
    return 0.5 * np.sum(T.mass * st["v"] ** 2) + T.energy(st["phi"], st["q"], st["Uc"], st["Um"])


# ------------------------------------------------------------------ retractions
def retr_exp(U, A):
    return U @ expm_so3(A)


def retr_t2ns(m):
    def r(U, A):
        I = np.eye(U.shape[-1])
        Y = U @ (I + A + 0.5 * A @ A)
        for _ in range(m):
            Y = 0.5 * Y @ (3 * I - np.swapaxes(Y, 1, 2) @ Y)
        return Y
    return r


def polar(U):
    W, _, Vt = np.linalg.svd(U)
    return W @ Vt


# ------------------------------------------------------------------ C-step (gate + links)
def c_step(T, st, tau0, retr, c=1e-4, maxhalf=40, gate=None):
    phi, q, Uc, Um = st["phi"], st["q"], st["Uc"], st["Um"]
    E0 = En(T, phi, q, Uc, Um)
    CNT["g"] += 1
    _, gq, GUc, GUm = T.grad(phi, q, Uc, Um)
    Oc = skewb(np.swapaxes(Uc, 1, 2) @ GUc)
    Om = skewb(np.swapaxes(Um, 1, 2) @ GUm)
    g2 = gq @ gq + np.sum(Oc * Oc) + np.sum(Om * Om)
    tau = tau0
    for _ in range(maxhalf):
        qn, Ucn, Umn = q - tau * gq, retr(Uc, -tau * Oc), retr(Um, -tau * Om)
        if gate is not None:  # orthogonality gate for approximate retractions (T2+NS)
            dfc = max(np.abs(np.swapaxes(Ucn, 1, 2) @ Ucn - np.eye(3)).max(),
                      np.abs(np.swapaxes(Umn, 1, 2) @ Umn - np.eye(3)).max())
            if not dfc <= gate:
                tau *= 0.5
                continue
        En_ = En(T, phi, qn, Ucn, Umn)
        if En_ <= E0 - c * tau * g2:
            return dict(phi=phi, v=st["v"], q=qn, Uc=Ucn, Um=Umn)
        tau *= 0.5
    return st  # identity step: still monotone


# ------------------------------------------------------------------ DG mechanical step
def dgrad(T, x, xp, q, Uc, Um):
    D = xp - x
    xb = 0.5 * (x + xp)
    g = Gphi(T, xb, q, Uc, Um)
    nD2 = D @ D
    if nD2 < 1e-24 * (1.0 + x @ x):
        return g
    return g + (En(T, xp, q, Uc, Um) - En(T, x, q, Uc, Um) - g @ D) / nD2 * D


def fd_hessian(T, x, q, Uc, Um, eps=1e-6):
    CNT["hess"] += 1
    g0 = Gphi(T, x, q, Uc, Um)
    H = np.empty((x.size, x.size))
    for k in range(x.size):
        e = np.zeros_like(x)
        e[k] = eps
        H[:, k] = (Gphi(T, x + e, q, Uc, Um) - g0) / eps
    return 0.5 * (H + H.T)


def m_step_dg(T, st, h, theta=0.5, tol=1e-11, depth=0, stats=None, conservative=False):
    phi, v, q, Uc, Um = st["phi"], st["v"], st["q"], st["Uc"], st["Um"]
    M, Gam = T.mass, T.gam
    G = T.G_matrix(Uc, Um)

    def F(u):
        return 2 * M * (u - v) / h + dgrad(T, phi, phi + h * u, q, Uc, Um) + Gam * u - G @ u

    u = v.copy()
    ok = False
    for it in range(60):  # Picard: u = v - (h/2) M^{-1} (dg + Gam u - G u)
        r = F(u)
        if np.linalg.norm(r) <= tol * (1 + np.linalg.norm(M * v) / h):
            ok = True
            break
        un = u - 0.5 * h * r / M
        if not np.all(np.isfinite(un)) or np.linalg.norm(un) > 1e6:
            break
        u = un
    if not ok:  # simplified Newton with an FD Hessian at the predicted midpoint
        u = v.copy()
        Hs = fd_hessian(T, phi + 0.5 * h * u, q, Uc, Um)
        Jac = np.diag(2 * M / h + Gam) + 0.5 * h * Hs - G
        for it in range(40):
            r = F(u)
            if np.linalg.norm(r) <= tol * (1 + np.linalg.norm(M * v) / h):
                ok = True
                break
            CNT["solve"] += 1
            u = u - np.linalg.solve(Jac, r)
            if not np.all(np.isfinite(u)) or np.linalg.norm(u) > 1e6:
                break
            if it == 12:
                Hs = fd_hessian(T, phi + 0.5 * h * u, q, Uc, Um)
                Jac = np.diag(2 * M / h + Gam) + 0.5 * h * Hs - G
    r = F(u)
    accept = ok and (conservative or (u @ r) <= (1 - theta) * (u @ (Gam * u)))
    if not accept:
        if depth >= 6:
            # Def. DG-Lie: at the maximal recursion depth D_max = 6 the M-part of this sub-step is the
            # identity (phi', v') = (phi, v); L is unchanged, so the composed map stays monotone.
            if stats is not None:
                stats["identity"] = stats.get("identity", 0) + 1
            return dict(phi=phi, v=v, q=q, Uc=Uc, Um=Um)
        if stats is not None:
            stats["halvings"] = stats.get("halvings", 0) + 1
        mid = m_step_dg(T, st, h / 2, theta, tol, depth + 1, stats, conservative)
        return m_step_dg(T, mid, h / 2, theta, tol, depth + 1, stats, conservative)
    return dict(phi=phi + h * u, v=2 * u - v, q=q, Uc=Uc, Um=Um)


def step_dg(T, st, h, retr=retr_exp, stats=None, gate=None):
    st = c_step(T, st, T.P["eta_U"] * h, retr, gate=gate)
    return m_step_dg(T, st, h, stats=stats)


# ------------------------------------------------------------------ explicit RDKD
def step_rdkd(T, st, h, retr=retr_exp):
    phi, v, q, Uc, Um = st["phi"], st["v"], st["q"], st["Uc"], st["Um"]
    v = T.gyro_rotate(v, Uc, Um, h)
    v = v * np.exp(-h * T.gam / T.mass)
    v = v - h * Gphi(T, phi, q, Uc, Um) / T.mass
    phi = phi + h * v
    return c_step(T, dict(phi=phi, v=v, q=q, Uc=Uc, Um=Um), T.P["eta_U"] * h, retr)


def rdkd_mech(T, st, h):
    phi, v = st["phi"], st["v"]
    v = T.gyro_rotate(v, st["Uc"], st["Um"], h)
    v = v * np.exp(-h * T.gam / T.mass)
    v = v - h * Gphi(T, phi, st["q"], st["Uc"], st["Um"]) / T.mass
    return phi + h * v, v


# ------------------------------------------------------------------ v1.1 Strang splitting
def rot_cayley(T, v, Uc, Um, s):
    CNT["solve"] += 1
    sm = np.sqrt(T.mass)
    Gt = T.G_matrix(Uc, Um) / np.outer(sm, sm)
    I = np.eye(v.size)
    return np.linalg.solve(I - 0.5 * s * Gt, (I + 0.5 * s * Gt) @ (sm * v)) / sm


def rot_explicit_sym(T, v, Uc, Um, s):
    v = T.gyro_rotate(v, Uc, Um, s / 2)
    return T.gyro_rotate(v, Uc, Um, s / 2, reverse=True)


def step_strang(T, st, h, rot, retr=retr_exp, use_c=True, Jdrive=None):
    if use_c:
        st = c_step(T, st, T.P["eta_U"] * h / 2, retr)
    phi, v, q, Uc, Um = st["phi"], st["v"], st["q"], st["Uc"], st["Um"]
    damp = np.exp(-0.5 * h * T.gam / T.mass)
    v = v * damp
    v = rot(T, v, Uc, Um, h / 2)
    v = v - 0.5 * h * Gphi(T, phi, q, Uc, Um) / T.mass
    phi = phi + h * v
    v = v - 0.5 * h * Gphi(T, phi, q, Uc, Um) / T.mass
    v = rot(T, v, Uc, Um, h / 2)
    v = v * damp
    st = dict(phi=phi, v=v, q=q, Uc=Uc, Um=Um)
    if use_c:
        st = c_step(T, st, T.P["eta_U"] * h / 2, retr)
    return st


def run(T, st, h, tend, stepper, record=True):
    n = int(round(tend / h))
    Ls = [L_of(T, st)]
    for _ in range(n):
        st = stepper(T, st, h)
        Ls.append(L_of(T, st))
        if not np.isfinite(Ls[-1]) or Ls[-1] > 1e8:
            break
    return st, np.array(Ls)


def incr_report(Ls):
    d = np.diff(Ls)
    tolv = 1e-12 * np.maximum(1.0, np.abs(Ls[:-1]))
    bad = d > tolv
    return int(bad.sum()), (d[bad] / np.abs(Ls[:-1][bad])).max() if bad.any() else 0.0


def main():
    np.seterr(over="ignore", invalid="ignore")  # diverging trial iterates are rejected by the accept test
    t0 = time.time()
    T = Toy(L=4, d=3, seed=0)
    st0 = T.random_state(seed=21)
    st0["phi"] *= 1.5
    st0["v"] *= 2.0
    N = st0["phi"].size
    print("=== I0: residual identity  L' - L = -h vb.Gam.vb + h vb.r  for ARBITRARY vb (not only solutions) ===")
    rng = np.random.default_rng(5)
    worst = 0.0
    for k in range(5):
        h = [0.01, 0.1, 1.0, 3.0, 10.0][k]
        u = rng.standard_normal(N)
        G = T.G_matrix(st0["Uc"], st0["Um"])
        phi, v = st0["phi"], st0["v"]
        r = 2 * T.mass * (u - v) / h + dgrad(T, phi, phi + h * u, st0["q"], st0["Uc"], st0["Um"]) + T.gam * u - G @ u
        new = dict(st0, phi=phi + h * u, v=2 * u - v)
        lhs = L_of(T, new) - L_of(T, st0)
        rhs = -h * u @ (T.gam * u) + h * u @ r
        worst = max(worst, abs(lhs - rhs) / max(1.0, abs(lhs)))
    print(f"  max relative mismatch over h in {{0.01,0.1,1,3,10}}: {worst:.1e}")

    print("=== I1: monotonicity of L_n on the full system (J=0), start L0 = %.4f, T_end = 30 ===" % L_of(T, st0))
    res = {}
    print("  (#increases counts L_{n+1} - L_n > 1e-12 max(1,|L_n|); 'raw' counts every L_{n+1} > L_n)")
    for h in (0.05, 0.25, 1.0, 4.0):
        stats = dict(halvings=0, identity=0)
        for k in CNT:
            CNT[k] = 0
        t1 = time.time()
        _, Ls = run(T, st0, h, 30.0, lambda T_, s_, h_: step_dg(T_, s_, h_, stats=stats))
        nst = len(Ls) - 1
        ni, mx = incr_report(Ls)
        nraw = int(np.sum(np.diff(Ls) > 0))
        res[("DG", h)] = Ls
        print(f"  DG-Lie(exp)  h={h:5.2f}: steps {nst:4d}, #increases {ni} (raw {nraw}), max rel. increase {mx:.1e}, L_end {Ls[-1]:.8f};"
              f" per step: grads {CNT['g'] / nst:6.1f}, energies {CNT['E'] / nst:6.1f}, FD-Hessians {CNT['hess'] / nst:.2f},"
              f" solves {CNT['solve'] / nst:.1f}, halvings {stats['halvings']}, identity fallbacks {stats['identity']};"
              f" {1e3 * (time.time() - t1) / nst:.1f} ms/step")
    for m, gate in ((1, None), (2, None), (1, 1e-10), (2, 1e-10)):
        for h in (0.25, 1.0):
            stats = dict(halvings=0)
            st = dict(st0)
            Ls, Lp, dmax = [L_of(T, st)], [L_of(T, st)], 0.0
            for _ in range(int(30 / h)):
                st = step_dg(T, st, h, retr=retr_t2ns(m), stats=stats, gate=gate)
                Ls.append(L_of(T, st))
                Uc, Um = st["Uc"], st["Um"]
                dmax = max(dmax, np.abs(np.swapaxes(Uc, 1, 2) @ Uc - np.eye(3)).max(),
                           np.abs(np.swapaxes(Um, 1, 2) @ Um - np.eye(3)).max())
                Lp.append(L_of(T, dict(st, Uc=polar(Uc), Um=polar(Um))))
            ni, mx = incr_report(np.array(Ls))
            nip, mxp = incr_report(np.array(Lp))
            print(f"  DG-Lie(T2+NS, m={m}, gate={gate}) h={h:4.2f}: ambient L #incr {ni} (max {mx:.1e}); polar-projected L #incr {nip}"
                  f" (max {mxp:.1e}); max |U^T U - I|_max = {dmax:.1e}; |L_end(ambient) - L_end(polar)| = {abs(Ls[-1] - Lp[-1]):.1e}")

    # explicit scheme: estimate l_M along the DG(0.05) trajectory
    lM = 0.0
    st = dict(st0)
    sm = 1 / np.sqrt(T.mass)
    for k in range(0, 600, 30):
        H = fd_hessian(T, st["phi"], st["q"], st["Uc"], st["Um"])
        lM = max(lM, np.abs(np.linalg.eigvalsh(H * np.outer(sm, sm))).max())
        for _ in range(30):
            st = step_dg(T, st, 0.05)
    nu = (T.gam / T.mass).min()
    hstar = min(nu / lM, 1 / np.sqrt(2 * lM))
    print(f"  explicit bound: nu_min = {nu:.3f}, sampled l_M = {lM:.4f} -> h* = min(nu/l_M, 1/sqrt(2 l_M)) = {hstar:.5f}")
    for fac in (1, 4, 16, 64):
        h = hstar * fac
        for k in CNT:
            CNT[k] = 0
        t1 = time.time()
        _, Ls = run(T, st0, h, 30.0, step_rdkd)
        nst = len(Ls) - 1
        ni, mx = incr_report(Ls)
        print(f"  RDKD explicit h={h:.5f} ({fac:2d} h*): steps {nst:5d}, #increases {ni}, max rel. increase {mx:.1e},"
              f" L_end {Ls[-1]:.8f}; grads/step {CNT['g'] / nst:.1f}; {1e3 * (time.time() - t1) / nst:.2f} ms/step")
    for name, rot in (("STR-C (v1.1, global Cayley)", rot_cayley), ("STR-X (symmetric edge-split)", rot_explicit_sym)):
        for h in (0.05, 0.1, 0.2, 0.4, 0.8):
            for k in CNT:
                CNT[k] = 0
            t1 = time.time()
            _, Ls = run(T, st0, h, 30.0, lambda T_, s_, h_: step_strang(T_, s_, h_, rot))
            nst = len(Ls) - 1
            ni, mx = incr_report(Ls)
            print(f"  {name} h={h:4.2f}: #increases {ni:3d} of {nst}, max rel. increase {mx:.1e}, L_end {Ls[-1]:.6g};"
                  f" solves/step {CNT['solve'] / nst:.1f}; {1e3 * (time.time() - t1) / nst:.2f} ms/step")

    print("=== I1b: mechanical part only (q, U frozen, Gam > 0): monotonicity of K + E ===")
    for name, stepper in (("DG", lambda T_, s_, h_: m_step_dg(T_, s_, h_)),
                          ("STR-C", lambda T_, s_, h_: step_strang(T_, s_, h_, rot_cayley, use_c=False)),
                          ("STR-X", lambda T_, s_, h_: step_strang(T_, s_, h_, rot_explicit_sym, use_c=False)),
                          ("RDKD", lambda T_, s_, h_: dict(s_, **dict(zip(("phi", "v"), rdkd_mech(T_, s_, h_)))))):
        out = []
        for h in (0.01, 0.05, 0.1, 0.2, 0.3):
            _, Ls = run(T, st0, h, 30.0, stepper)
            ni, mx = incr_report(Ls)
            out.append(f"h={h}: {ni}/{len(Ls) - 1} (max {mx:.1e})")
        print(f"  {name:5s} #increases: " + "; ".join(out))
    print("=== I1c: adversarial near-linear single-mode start (stiffest M-normalised mode, v = 0), q and U frozen ===")
    from t7_dissipation import descend
    eq, _, _ = descend(T, T.random_state(seed=7), tol=1e-8)
    Hs = fd_hessian(T, eq["phi"], eq["q"], eq["Uc"], eq["Um"])
    sm = 1 / np.sqrt(T.mass)
    lam, W = np.linalg.eigh(Hs * np.outer(sm, sm))
    base_gyro = (T.kap_c.copy(), T.kap_m.copy(), T.Om_c.copy(), T.Om_m.copy())
    for gscale in (1.0, 0.0):
        T.kap_c, T.kap_m, T.Om_c, T.Om_m = [gscale * a for a in base_gyro]
        adv0 = dict(eq, phi=eq["phi"] + 0.05 * sm * W[:, -1], v=np.zeros_like(eq["phi"]))
        out = []
        for name, stepper in (("DG", lambda T_, s_, h_: m_step_dg(T_, s_, h_)),
                              ("STR-C", lambda T_, s_, h_: step_strang(T_, s_, h_, rot_cayley, use_c=False)),
                              ("STR-X", lambda T_, s_, h_: step_strang(T_, s_, h_, rot_explicit_sym, use_c=False))):
            for h in (0.05, 0.1, 0.2):
                _, Ls = run(T, adv0, h, 20.0, stepper)
                d = np.diff(Ls)
                bad = d > 1e-13 * np.abs(Ls[:-1])
                out.append(f"{name} h={h}: {int(bad.sum())}/{len(d)} (max {d.max():.1e})")
        print(f"  gyro scale {gscale}, omega_max^2 = {lam[-1]:.3f}, nu = gamma/m in [{(T.gam / T.mass).min():.2f},"
              f" {(T.gam / T.mass).max():.2f}]:\n    " + "\n    ".join(out))
    T.kap_c, T.kap_m, T.Om_c, T.Om_m = base_gyro
    print("=== I2: energy-error order on the conservative mechanical part (Gam = 0, q and U frozen), T = 1 ===")
    gam_save = T.gam.copy()
    T.gam = np.zeros_like(T.gam)
    stc = dict(st0)
    stc["phi"] = st0["phi"] / 1.5
    H0 = L_of(T, stc)
    for name, stepper in (("DG (Gonzalez + midpoint gyro)", lambda T_, s_, h_: m_step_dg(T_, s_, h_, tol=1e-13, conservative=True)),
                          ("STR-C (Verlet + Cayley)", lambda T_, s_, h_: step_strang(T_, s_, h_, rot_cayley, use_c=False)),
                          ("STR-X (Verlet + sym. edge rot.)", lambda T_, s_, h_: step_strang(T_, s_, h_, rot_explicit_sym, use_c=False)),
                          ("Lie RKD (rot, kick, drift)", None)):
        errs = []
        for h in (0.02, 0.01, 0.005):
            if stepper is None:
                def stp(T_, s_, h_):
                    v = T_.gyro_rotate(s_["v"], s_["Uc"], s_["Um"], h_)
                    v = v - h_ * Gphi(T_, s_["phi"], s_["q"], s_["Uc"], s_["Um"]) / T_.mass
                    return dict(s_, phi=s_["phi"] + h_ * v, v=v)
                _, Ls = run(T, stc, h, 1.0, stp)
            else:
                _, Ls = run(T, stc, h, 1.0, stepper)
            errs.append(np.abs(Ls - H0).max())
        o1 = np.log2(errs[0] / errs[1]) if errs[1] > 0 else float("nan")
        o2 = np.log2(errs[1] / errs[2]) if errs[2] > 0 else float("nan")
        print(f"  {name:36s}: max|H-H0| at h=0.02/0.01/0.005 = {errs[0]:.2e} / {errs[1]:.2e} / {errs[2]:.2e};"
              f" observed order {o1:.2f}, {o2:.2f}")
    T.gam = gam_save
    print(f"runtime {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
