"""Chapter 7, sections 7.2-7.4 -- referee checks complementing t7_dissipation.py, t7_integrators.py, t7_handoff.py.

R6  linearisation of the toy (t7_toy.Toy, 416 dims) at the minimum and at the saddle with the gyroscopic matrix
    entered EXACTLY: A(s) = A_0 + s A_1, S = Hessian of L (central differences of the analytic gradient).
    ker S (velocity part 0) = ker A exactly, so the nonzero spectrum is that of A on the quotient by ker S.
    For s in {0,1,3,10,30,100,300,1000}: max Re, min |Re|, #(Re >= 0) and the Lyapunov quotient
    Re(lambda) = -|C w|^2 / (w^* S w) for every eigenpair (independent sign check).
    Also: 2-DOF isotropic example z'' + (gamma + i s) z' + k z = 0, exact slow root (decay ~ k gamma / s^2).
R8  observed order (successive differences) of DG-Lie compositions with the C stage as ONE explicit Riemannian
    gradient step (Euler type):  Lie  M_h C_h;  symmetric  C_{h/2} M_h C_{h/2};  adjoint-symmetric
    C*_{h/2} M_h C_{h/2}  (C* = implicit gradient step = adjoint of C);  M_h alone (q, U frozen);
    h = 0.04 / 2^k, k = 0..6, T_end = 0.4.
R9  robustness of the reference DG implementation (t7_integrators.step_dg): starts at the equilibrium plus
    perturbations 1e-3 .. 1e-12, and large steps h in {2, 8, 32} from random states.
R10 explicit RDKD on quadratic energies (l_M exact): worst-case one-step growth of L over ALL states,
    rho(h) = lambda_max(Q^{-1/2} Phi^T Q Phi Q^{-1/2}), Q = diag(K, M); random SPD K, diagonal M, SPD Gamma,
    exact gyroscopic rotation; rho at h <= h*, and h_crit / h*; instances where the double-precision rho
    exceeds 1 by round-off are re-evaluated with 50-digit arithmetic (mpmath).  Also the 1-DOF Strang map O B D B O:
    closed-form state (x, v) = (0, 1) whose L increases (v1.1 splitting is not monotone).
R11 6B: a redundant metric with Schur complement S = 0 but M_fc != M_ff P does coordinate work at re-splitting.
Run:  OMP_NUM_THREADS=1 python3 -I t7_ref_dynamics.py
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # no __pycache__ next to the scripts or in the cwd
import numpy as np  # noqa: E402
from scipy.linalg import expm  # noqa: E402
from t7_toy import Toy, expm_so3, skewb  # noqa: E402
from t7_dissipation import field, unpack, pack_field, dL_dy, jac, descend, newton_polish, scaled  # noqa: E402
from t7_integrators import m_step_dg, step_dg, L_of  # noqa: E402


# ============================================================================ R6
def r6():
    print("=" * 78)
    print("R6. exact-G linearisation on the quotient by ker S (toy: periodic 4x4, comp+mem, d=3)")
    T = Toy(L=4, d=3, seed=0)
    base_gyro = (T.kap_c.copy(), T.kap_m.copy(), T.Om_c.copy(), T.Om_m.copy())
    st0 = T.random_state(seed=7)
    st0["phi"] *= 0.5
    eq, _, _ = descend(T, st0)
    eq, gn = newton_polish(T, eq)
    eq["v"] = np.zeros_like(eq["phi"])
    sad = dict(phi=np.zeros_like(eq["phi"]), v=np.zeros_like(eq["phi"]), q=np.zeros(T.ne),
               Uc=np.tile(np.eye(3), (T.ne, 1, 1)), Um=np.tile(np.eye(3), (T.ne, 1, 1)))
    n1, ne = eq["phi"].size, T.ne
    nc = n1 + ne + 6 * ne
    ntot = nc + n1
    iphi = np.arange(0, n1)
    iv = np.arange(n1, 2 * n1)
    iq = np.arange(2 * n1, 2 * n1 + ne)
    iw = np.arange(2 * n1 + ne, ntot)
    iconf = np.concatenate([iphi, iq, iw])
    P = T.P
    Minv = 1.0 / T.mass
    print(f"  equilibrium: |grad E| after Newton polish = {gn:.1e}")
    out = {}
    for name, st in (("minimum", eq), ("saddle", sad)):
        base = dict(Uc=st["Uc"], Um=st["Um"])

        def gconf(x):
            y = np.zeros(ntot)
            y[iconf] = x
            return dL_dy(T, unpack(T, y, base))[iconf]

        x0 = np.zeros(nc)
        x0[:n1] = st["phi"]
        x0[n1:n1 + ne] = st["q"]
        S = jac(gconf, x0, 1e-5)
        asym = np.abs(S - S.T).max() / np.abs(S).max()
        S = 0.5 * (S + S.T)
        mu, V = np.linalg.eigh(S)
        order = np.argsort(np.abs(mu))
        amu = np.abs(mu[order])
        tolk = 1e-7 * amu[-1]
        nker = int(np.sum(amu < tolk))
        Qc = V[:, np.abs(mu) >= tolk]
        A0 = np.zeros((ntot, ntot))
        A0[np.ix_(iphi, iv)] = np.eye(n1)
        A0[np.ix_(iv, iconf)] = -Minv[:, None] * S[:n1, :]
        A0[np.ix_(iv, iv)] = np.diag(-T.gam * Minv)
        A0[np.ix_(iq, iconf)] = -P["eta_q"] * S[n1:n1 + ne, :]
        A0[np.ix_(iw, iconf)] = -0.5 * P["eta_U"] * S[n1 + ne:, :]
        scaled(T, 1.0, base_gyro)
        G1 = T.G_matrix(st["Uc"], st["Um"])
        A1 = np.zeros((ntot, ntot))
        A1[np.ix_(iv, iv)] = Minv[:, None] * G1
        y0 = np.zeros(ntot)
        y0[iphi] = st["phi"]
        y0[iq] = st["q"]
        Afd = jac(lambda y: pack_field(field(T, unpack(T, y, base))[0]), y0, 1e-6)
        dA = np.abs(A0 + A1 - Afd).max() / np.abs(Afd).max()
        Sfull = np.zeros((ntot, ntot))
        Sfull[np.ix_(iconf, iconf)] = S
        Sfull[np.ix_(iv, iv)] = np.diag(T.mass)
        CtC = np.zeros((ntot, ntot))
        CtC[np.ix_(iv, iv)] = np.diag(T.gam)
        Sq, Sw = Sfull[iq, :], Sfull[iw, :]
        CtC += P["eta_q"] * Sq.T @ Sq + 0.5 * P["eta_U"] * Sw.T @ Sw
        B = np.zeros((ntot, Qc.shape[1] + n1))
        B[iconf, :Qc.shape[1]] = Qc
        B[iv, Qc.shape[1]:] = np.eye(n1)
        print(f"  {name}: Hessian asymmetry {asym:.1e}; |A_exact(s=1) - A_FD|/|A| = {dA:.1e};"
              f" ker S: {nker} (|mu| just below / above the cut: {amu[nker - 1]:.1e} / {amu[nker]:.1e},"
              f" |mu|max {amu[-1]:.2f}); quotient dim {B.shape[1]}")
        rows = []
        for s in (0.0, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0):
            Ar = B.T @ (A0 + s * A1) @ B
            lam, W = np.linalg.eig(Ar)
            w = B @ W
            num = np.real(np.einsum("ij,ik,kj->j", w.conj(), CtC, w))
            den = np.real(np.einsum("ij,ik,kj->j", w.conj(), Sfull, w))
            ok = np.abs(den) > 1e-8
            re_pred = -num[ok] / den[ok]
            disc = np.abs(lam.real[ok] - re_pred).max()
            nonneg = int(np.sum(lam.real >= 0.0))
            rows.append((s, lam.real.max(), np.abs(lam.real).min(), nonneg, disc, np.abs(lam).max(),
                         (num < 1e-300).sum()))
            print(f"    s={s:7.1f}: |lambda|max {np.abs(lam).max():9.3g}; max Re {lam.real.max():+.4e};"
                  f" min|Re| {np.abs(lam.real).min():.4e}; #Re>=0 {nonneg}; Lyapunov quotient"
                  f" |Re - (-|Cw|^2/w*Sw)|max = {disc:.1e}; #(|Cw|=0) {(num <= 0).sum()}")
        out[name] = rows
    r = out["minimum"]
    k1 = -np.log(r[-1][1] / r[-3][1]) / np.log(10.0)
    k2 = -np.log(r[-2][1] / r[-4][1]) / np.log(10.0)
    print(f"  minimum: slope of log(-max Re) vs log s: s=100->1000: {k1:.3f}; s=30->300: {k2:.3f}")
    print("  2-DOF isotropic example z'' + (gamma + i s) z' + k z = 0 (k = 1, gamma = 0.3): slow root")
    k, g = 1.0, 0.3
    for s in (1.0, 10.0, 100.0, 1000.0):
        roots = np.roots([1.0, g + 1j * s, k])
        slow = roots[np.argmin(np.abs(roots))]
        print(f"    s={s:7.1f}: slow root {slow.real:+.6e} {slow.imag:+.6e} i;  Re * (gamma^2+s^2)/(k gamma) = "
              f"{slow.real * (g * g + s * s) / (k * g):+.6f}")
    return T, eq, base_gyro


# ============================================================================ R8
def dist(a, b):
    return np.sqrt(np.sum((a["phi"] - b["phi"]) ** 2) + np.sum((a["v"] - b["v"]) ** 2)
                   + np.sum((a["q"] - b["q"]) ** 2) + np.sum((a["Uc"] - b["Uc"]) ** 2)
                   + np.sum((a["Um"] - b["Um"]) ** 2))


def c_explicit(T, st, tq, tu):
    _, gq, GUc, GUm = T.grad(st["phi"], st["q"], st["Uc"], st["Um"])
    Oc = skewb(np.swapaxes(st["Uc"], 1, 2) @ GUc)
    Om = skewb(np.swapaxes(st["Um"], 1, 2) @ GUm)
    return dict(st, q=st["q"] - tq * gq, Uc=st["Uc"] @ expm_so3(-tu * Oc), Um=st["Um"] @ expm_so3(-tu * Om))


def c_implicit(T, st, tq, tu, tol=1e-15, maxit=300):
    """adjoint of c_explicit: q' = q - tq g(q',U'), U' = U exp(-tu Omega(q',U')) (fixed-point iteration)."""
    cur = dict(st)
    for _ in range(maxit):
        _, gq, GUc, GUm = T.grad(st["phi"], cur["q"], cur["Uc"], cur["Um"])
        Oc = skewb(np.swapaxes(cur["Uc"], 1, 2) @ GUc)
        Om = skewb(np.swapaxes(cur["Um"], 1, 2) @ GUm)
        new = dict(st, q=st["q"] - tq * gq, Uc=st["Uc"] @ expm_so3(-tu * Oc), Um=st["Um"] @ expm_so3(-tu * Om))
        d = dist(new, cur)
        cur = new
        if d < tol:
            break
    return cur


def r8():
    print("=" * 78)
    print("R8. observed order of DG-Lie compositions (C stage = one explicit gradient step; T_end = 0.4)")
    T = Toy(L=4, d=3, seed=0)
    eta_q, eta_U = T.P["eta_q"], T.P["eta_U"]
    st0 = T.random_state(seed=21)
    schemes = {
        "Lie  M_h C_h": lambda s, h: m_step_dg(T, c_explicit(T, s, eta_q * h, eta_U * h), h, tol=1e-13),
        "Sym  C_h/2 M_h C_h/2": lambda s, h: c_explicit(
            T, m_step_dg(T, c_explicit(T, s, eta_q * h / 2, eta_U * h / 2), h, tol=1e-13), eta_q * h / 2, eta_U * h / 2),
        "Sym* C*_h/2 M_h C_h/2": lambda s, h: c_implicit(
            T, m_step_dg(T, c_explicit(T, s, eta_q * h / 2, eta_U * h / 2), h, tol=1e-13), eta_q * h / 2, eta_U * h / 2),
        "M_h only (q,U frozen)": lambda s, h: m_step_dg(T, s, h, tol=1e-13),
    }
    hs = [0.04, 0.02, 0.01, 0.005, 0.0025, 0.00125, 0.000625]
    Tend = 0.4
    for name, stp in schemes.items():
        t1 = time.time()
        finals = []
        incr = 0
        for h in hs:
            st = dict(st0)
            Lp = L_of(T, st)
            for _ in range(int(round(Tend / h))):
                st = stp(st, h)
                Ln = L_of(T, st)
                incr += int(Ln > Lp)
                Lp = Ln
            finals.append(st)
        e = [dist(finals[i], finals[i + 1]) for i in range(len(finals) - 1)]
        orders = [np.log2(e[i] / e[i + 1]) for i in range(len(e) - 1)]
        print(f"  {name:24s}: |x_h - x_h/2| = " + " / ".join(f"{x:.2e}" for x in e)
              + "; observed orders " + ", ".join(f"{o:.2f}" for o in orders)
              + f"; L increases {incr}; {time.time() - t1:.1f} s")


# ============================================================================ R9
def r9(T, eq):
    print("=" * 78)
    print("R9. robustness of the reference DG-Lie implementation (t7_integrators.step_dg)")
    rng = np.random.default_rng(3)
    n = eq["phi"].size
    for eps in (1e-3, 1e-6, 1e-9, 1e-12):
        res = []
        for h in (0.25, 1.0, 4.0):
            st = dict(eq, phi=eq["phi"] + eps * rng.standard_normal(n), v=eps * rng.standard_normal(n))
            fails, incr_raw, incr_ulp, maxinc = 0, 0, 0, 0.0
            sts = dict(halvings=0, identity=0)
            try:
                for _ in range(5):
                    st2 = step_dg(T, st, h, stats=sts)
                    L1, L2 = L_of(T, st), L_of(T, st2)
                    if L2 > L1:
                        incr_raw += 1
                        maxinc = max(maxinc, L2 - L1)
                        if L2 - L1 > 8 * np.finfo(float).eps * abs(L1):
                            incr_ulp += 1
                    st = st2
            except RuntimeError:
                fails += 1
            res.append(f"h={h}: fail {fails}, identity-fallbacks {sts['identity']}, incr {incr_raw}"
                       f" (>8ulp: {incr_ulp}, max {maxinc:.1e})")
        print(f"  eq + {eps:.0e} noise: " + "; ".join(res))
    t_budget = time.time() + 150.0
    for h in (2.0, 8.0, 32.0):
        res = []
        for seed in (0, 1, 2):
            if time.time() > t_budget:
                res.append(f"seed {seed}: skipped (time budget)")
                continue
            st = T.random_state(seed=seed)
            stats = dict(halvings=0, identity=0)
            t1 = time.time()
            fails, incr, Ls = 0, 0, [L_of(T, st)]
            try:
                for _ in range(3):
                    st = step_dg(T, st, h, stats=stats)
                    Ls.append(L_of(T, st))
                    incr += int(Ls[-1] > Ls[-2])
            except RuntimeError:
                fails += 1
            res.append(f"seed {seed}: L {Ls[0]:.2f}->{Ls[-1]:.2f}, incr {incr}, fail {fails}, halvings {stats['halvings']},"
                       f" identity {stats['identity']},"
                       f" {(time.time() - t1) / max(1, len(Ls) - 1):.2f} s/step")
        print(f"  h={h:4.1f}: " + "; ".join(res))


# ============================================================================ R10
def rdkd_map(K, m, Gam, Gs, h):
    """linear RDKD map on y = (x, v): v <- M^-1/2 exp(h Gt) M^1/2 v; v <- exp(-h M^-1 Gam) v;
    v <- v - h M^-1 K x; x <- x + h v."""
    n = K.shape[0]
    mh = np.sqrt(m)
    Gt = Gs / np.outer(mh, mh)
    R = (expm(h * Gt) * mh[None, :]) / mh[:, None]
    D = expm(-h * Gam / m[:, None])
    DR = D @ R
    Phi = np.zeros((2 * n, 2 * n))
    Phi[n:, :n] = -h * K / m[:, None]
    Phi[n:, n:] = DR
    Phi[:n, :n] = np.eye(n) + h * Phi[n:, :n]
    Phi[:n, n:] = h * DR
    return Phi


def growth(Phi, K, m):
    n = K.shape[0]
    Q = np.zeros((2 * n, 2 * n))
    Q[:n, :n] = K
    Q[n:, n:] = np.diag(m)
    w, V = np.linalg.eigh(Q)
    Qmh = V @ np.diag(w ** -0.5) @ V.T
    return np.linalg.eigvalsh(Qmh @ Phi.T @ Q @ Phi @ Qmh).max()


def growth_mp(K, m, Gam, Gs, h, dps=50):
    """rho(h) for the same binary inputs evaluated with dps significant digits (mpmath)."""
    import mpmath as mp
    mp.mp.dps = dps
    n = K.shape[0]
    hm = mp.mpf(h)
    mh = [mp.sqrt(mp.mpf(x)) for x in m]
    Gt = mp.matrix(n, n)
    Gm = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            Gt[i, j] = mp.mpf(Gs[i, j]) / (mh[i] * mh[j])
            Gm[i, j] = -hm * mp.mpf(Gam[i, j]) / mp.mpf(m[i])
    E = mp.expm(hm * Gt)
    R = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            R[i, j] = E[i, j] * mh[j] / mh[i]
    DR = mp.expm(Gm) * R
    Phi = mp.matrix(2 * n, 2 * n)
    Q = mp.matrix(2 * n, 2 * n)
    for i in range(n):
        Q[n + i, n + i] = mp.mpf(m[i])
        for j in range(n):
            kij = -hm * mp.mpf(K[i, j]) / mp.mpf(m[i])
            Phi[n + i, j] = kij
            Phi[n + i, n + j] = DR[i, j]
            Phi[i, j] = (1 if i == j else 0) + hm * kij
            Phi[i, n + j] = hm * DR[i, j]
            Q[i, j] = mp.mpf(K[i, j])
    C = mp.cholesky(Q)
    Ci = mp.inverse(C)
    X = Ci * Phi.T * Q * Phi * Ci.T
    X = (X + X.T) / 2
    ev = mp.eigsy(X, eigvals_only=True)
    return max(ev)


def rand_spd(n, rng, lo, hi):
    Qo, _ = np.linalg.qr(rng.standard_normal((n, n)))
    X = Qo @ np.diag(np.exp(rng.uniform(np.log(lo), np.log(hi), n))) @ Qo.T
    return (X + X.T) / 2          # exactly symmetric in floating point (the theorem needs K = K^T)


def r10():
    print("=" * 78)
    print("R10. explicit RDKD on quadratic energies: worst-case one-step growth rho(h) of L over all states")
    rng = np.random.default_rng(10)
    worst_inside, worst_ratio, n_trials = -np.inf, np.inf, 0
    n_pos, pos_cases, worst_case = 0, [], None
    ratios = []
    for trial in range(800):
        n = int(rng.integers(1, 7))
        K = rand_spd(n, rng, 1e-2, 1e2)
        m = np.exp(rng.uniform(np.log(0.1), np.log(10.0), n))
        Gam = rand_spd(n, rng, 1e-3, 1e1)
        A = rng.standard_normal((n, n)) * np.exp(rng.uniform(np.log(0.01), np.log(100.0)))
        Gs = (A - A.T) / 2
        mh = np.sqrt(m)
        lM = np.linalg.eigvalsh(K / np.outer(mh, mh)).max()
        nu = np.linalg.eigvalsh(Gam / np.outer(mh, mh)).min()
        hstar = min(nu / lM, 1.0 / np.sqrt(2.0 * lM))
        g_in = max(growth(rdkd_map(K, m, Gam, Gs, f * hstar), K, m) for f in (0.05, 0.25, 0.5, 0.75, 1.0))
        if g_in - 1.0 > worst_inside:
            worst_case = (K, m, Gam, Gs, hstar)
        worst_inside = max(worst_inside, g_in - 1.0)
        if g_in - 1.0 > 0.0:
            n_pos += 1
            pos_cases.append((K, m, Gam, Gs, hstar))
        f = 1.0
        while f < 1e4:
            f *= 1.02
            if growth(rdkd_map(K, m, Gam, Gs, f * hstar), K, m) > 1.0 + 1e-12:
                break
        ratios.append(f)
        worst_ratio = min(worst_ratio, f)
        n_trials += 1
    ratios = np.array(ratios)
    print(f"  {n_trials} random instances (n = 1..6, K SPD cond <= 1e4, m in [0.1,10], Gamma SPD, gyroscope scale"
          f" 1e-2..1e2): max over h in (0, h*] of rho(h) - 1 = {worst_inside:+.2e} (theorem: <= 0)")
    mp_max = -1.0
    for (K, m, Gam, Gs, hstar) in pos_cases:
        for f in (0.05, 0.25, 0.5, 0.75, 1.0):
            mp_max = max(mp_max, float(growth_mp(K, m, Gam, Gs, f * hstar) - 1))
    print(f"  instances with double-precision rho - 1 > 0 at some h <= h*: {n_pos}; all re-evaluated at 50 digits"
          f": max rho - 1 = {mp_max:+.3e}")
    print(f"  first h > h* with rho > 1 (grid factor 1.02, cap 1e4): min ratio h_crit/h* = {worst_ratio:.3f}, median"
          f" {np.median(ratios):.2f}, max {ratios.max():.1f}")
    # adversarial refinement for n = 1 (no gyroscope): minimise h_crit / h* over (k, m, gamma)
    best = np.inf
    for k in np.exp(np.linspace(np.log(1e-2), np.log(1e2), 15)):
        for gam in np.exp(np.linspace(np.log(1e-3), np.log(1e2), 25)):
            K = np.array([[k]])
            m = np.array([1.0])
            Gm = np.array([[gam]])
            hstar = min(gam / k, 1.0 / np.sqrt(2.0 * k))
            if growth(rdkd_map(K, m, Gm, np.zeros((1, 1)), hstar), K, m) > 1.0 + 1e-12:
                best = -1.0
            f = 1.0
            while f < 1e3:
                f *= 1.02
                if growth(rdkd_map(K, m, Gm, np.zeros((1, 1)), f * hstar), K, m) > 1.0 + 1e-12:
                    break
            best = min(best, f) if best >= 0 else best
    print(f"  1-DOF grid 15x25 (k in [1e-2,1e2], gamma in [1e-3,1e2], m = 1, factor 1.02, cap 1e3): min h_crit/h* = {best:.3f}"
          f" (negative would mean a violation at h*)")
    print("  1-DOF Strang map O(h/2) B(h/2) D(h) B(h/2) O(h/2), k = m = 1, state (x, v) = (0, 1), L = 1/2:")
    for (h, g) in ((1.0, 0.1), (0.5, 0.01), (0.2, 1e-3), (0.2, 2e-3)):
        e1, e2 = np.exp(-g * h / 2), np.exp(-g * h)
        x1, v1 = h * e1, (1 - h * h / 2) * e2
        Lp = 0.5 * (x1 * x1 + v1 * v1)
        crit = h ** 2 * np.exp(-g * h) + (1 - h * h / 2) ** 2 * np.exp(-2 * g * h)
        print(f"    h={h}, gamma={g}: L' = {Lp:.10f}  (L' - L = {Lp - 0.5:+.3e}; criterion"
              f" h^2 e^(-gh) + (1-h^2/2)^2 e^(-2gh) = {crit:.8f} vs 1)")


# ============================================================================ R11
def r11():
    print("=" * 78)
    print("R11. 6B: Schur complement S = 0 alone does not imply zero coordinate work")
    rng = np.random.default_rng(11)
    N, m = 6, 2
    P = rng.standard_normal((N, m))
    Pp = P + rng.standard_normal((N, m))
    X = rng.standard_normal((N, N))
    Mff = X @ X.T + N * np.eye(N)
    A = np.hstack([P, np.eye(N)])
    Ap = np.hstack([Pp, np.eye(N)])
    for lab, MM in (("pull-back through A  (Thm 7.24 (c))", A.T @ Mff @ A),
                    ("pull-back through A' = [P', I], P' != P", Ap.T @ Mff @ Ap)):
        Mcc, Mcf, Mfc, Mff_ = MM[:m, :m], MM[:m, m:], MM[m:, :m], MM[m:, m:]
        S = Mcc - Mcf @ np.linalg.solve(Mff_, Mfc)
        cond_fc = np.abs(Mfc - Mff_ @ P).max()
        work = 0.0
        for _ in range(200):
            w = rng.standard_normal(m + N)
            d = rng.standard_normal(m)
            nvec = np.concatenate([d, -P @ d])            # kernel of A = [P, I]
            work = max(work, abs(0.5 * (w + nvec) @ MM @ (w + nvec) - 0.5 * w @ MM @ w))
        print(f"  {lab}: |S|_2 = {np.linalg.norm(S, 2):.1e}; |M_fc - M_ff P|_max = {cond_fc:.2e};"
              f" max coordinate work over 200 re-splittings = {work:.3e}")


def main():
    t0 = time.time()
    np.seterr(over="ignore", invalid="ignore")
    T, eq, base_gyro = r6()
    scaled(T, 1.0, base_gyro)
    r8()
    r9(T, eq)
    r10()
    r11()
    print(f"runtime {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
