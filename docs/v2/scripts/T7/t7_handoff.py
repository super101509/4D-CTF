"""Chapter 7, section 7.4: 6A field-preserving handoff and the 6B Schur-complement statement.

H1  6A refresh for arbitrary caches P (orthonormal, random, rank-deficient, zero, ill-conditioned, huge):
    persistent totals unchanged, reconstruction error, M0-orthogonality, kinetic cross term, naive stateful jump
H2  P only enters a preconditioner: implicit-midpoint steps solved by PCG with two-level preconditioners built
    from different P give the same trajectory up to the solver tolerance (P changes cost, not physics)
H3  multi-level telescoping refresh
H4  6B: re-split invariance <=> ker A in ker MM <=> MM = A^T M0 A (Schur complement 0); block-diagonal coarse
    inertia (v1.1 Formulation-B-like) gives P-dependent M_eff and P-dependent physical trajectories
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # no __pycache__ next to the scripts or in the cwd
import numpy as np

rng = np.random.default_rng(2024)


def spd_sqrt(M):
    w, V = np.linalg.eigh(M)
    w = np.clip(w, 0, None)
    return (V * np.sqrt(w)) @ V.T


def pinv_M(P, M0h):
    """P^{+,(M0)} = (M0^{1/2} P)^+ M0^{1/2}."""
    return np.linalg.pinv(M0h @ P) @ M0h


def grid_laplacian(n):
    N = n * n
    K = np.zeros((N, N))
    for x in range(n):
        for y in range(n):
            i = x * n + y
            for dx, dy in ((1, 0), (0, 1)):
                if x + dx < n and y + dy < n:
                    j = (x + dx) * n + y + dy
                    K[i, i] += 1
                    K[j, j] += 1
                    K[i, j] -= 1
                    K[j, i] -= 1
    return K


def energy(phi, Kmat, lam=0.25):
    return 0.5 * phi @ Kmat @ phi + lam * np.sum(phi ** 4)


def pcg(A, b, Bfun, tol=1e-13, maxit=2000):
    x = np.zeros_like(b)
    r = b.copy()
    z = Bfun(r)
    p = z.copy()
    rz = r @ z
    nb = np.linalg.norm(b)
    for k in range(maxit):
        if np.linalg.norm(r) <= tol * nb:
            return x, k
        Ap = A @ p
        a = rz / (p @ Ap)
        x += a * p
        r -= a * Ap
        z = Bfun(r)
        rz2 = r @ z
        p = z + (rz2 / rz) * p
        rz = rz2
    return x, maxit


def main():
    n = 8
    N = n * n
    m = 16
    B = rng.standard_normal((N, N))
    M0 = np.eye(N) + 0.5 * (B @ B.T) / N          # dense SPD mass
    M0h = spd_sqrt(M0)
    Kold = grid_laplacian(n) + 0.1 * np.eye(N)
    Knew = Kold + 0.05 * np.diag(rng.standard_normal(N))   # physical change U -> U' at the refresh
    phi = rng.standard_normal(N)
    v = rng.standard_normal(N)
    Pold = rng.standard_normal((N, m))
    caches = {
        "orthonormal (Euclidean Stiefel)": np.linalg.qr(rng.standard_normal((N, m)))[0],
        "random non-orthogonal": rng.standard_normal((N, m)),
        "rank-deficient (dup + zero cols)": None,
        "zero": np.zeros((N, m)),
        "ill-conditioned (cond ~1e12)": None,
        "huge entries (1e8)": 1e8 * rng.standard_normal((N, m)),
    }
    R = rng.standard_normal((N, m))
    R[:, m // 2:] = R[:, :m // 2]
    R[:, -1] = 0.0
    caches["rank-deficient (dup + zero cols)"] = R
    Q1, _ = np.linalg.qr(rng.standard_normal((N, m)))
    Q2, _ = np.linalg.qr(rng.standard_normal((m, m)))
    caches["ill-conditioned (cond ~1e12)"] = Q1 @ np.diag(np.logspace(0, -12, m)) @ Q2

    print("=== H1: 6A refresh P_old -> P_new for arbitrary caches (N=%d, m=%d, dense SPD M0, cond(M0)=%.1f) ===" %
          (N, m, np.linalg.cond(M0)))
    Etot = lambda ph, vv, K: 0.5 * vv @ M0 @ vv + energy(ph, K)
    E_before = Etot(phi, v, Kold)
    W_phys = Etot(phi, v, Knew) - E_before
    c_old = pinv_M(Pold, M0h) @ phi
    r_old = phi - Pold @ c_old
    cv_old = pinv_M(Pold, M0h) @ v
    rv_old = v - Pold @ cv_old
    for name, Pn in caches.items():
        Pp = pinv_M(Pn, M0h)
        c, cv = Pp @ phi, Pp @ v
        r, rv = phi - Pn @ c, v - Pn @ cv
        # persistent totals are the state: unchanged by construction
        phi_tot, v_tot = phi, v
        rec = max(np.abs(Pn @ c + r - phi).max() / np.abs(phi).max(), np.abs(Pn @ cv + rv - v).max() / np.abs(v).max())
        orth = np.linalg.norm(Pn.T @ M0 @ r) / max(np.linalg.norm(Pn) * np.linalg.norm(M0 @ r), 1e-300)
        cross = (Pn @ cv) @ M0 @ rv / (v @ M0 @ v)
        dE = Etot(phi_tot, v_tot, Knew) - E_before - W_phys
        # 6A-Reset
        rec_reset = np.abs(Pn @ np.zeros(m) + phi - phi).max()
        # naive stateful jump: keep (c_old, r_old) and swap the basis
        phi_naive = Pn @ c_old + r_old
        v_naive = Pn @ cv_old + rv_old
        jump = np.linalg.norm(phi_naive - phi) / np.linalg.norm(phi)
        dE_naive = Etot(phi_naive, v_naive, Knew) - E_before - W_phys
        print(f"  {name:34s}: dphi_tot=dv_tot=0 (stored); reconstruct err {rec:.1e}; |P^T M0 r|_rel {orth:.1e};"
              f" K cross-term/K {cross:+.1e}; dE_tot - W_phys = {dE:+.1e} (Reset: {rec_reset:.0e});"
              f" naive jump |dphi|/|phi| = {jump:.3g}, dE - W_phys = {dE_naive:+.3g}")
    # Euclidean (non-M0) pseudo-inverse: totals still exact, but cross term appears
    Pn = caches["random non-orthogonal"]
    cv = np.linalg.pinv(Pn) @ v
    rv = v - Pn @ cv
    print(f"  Euclidean pinv instead of M0-weighted (random P): totals exact, K cross-term/K = {(Pn @ cv) @ M0 @ rv / (v @ M0 @ v):+.3f}")

    print("=== H2: P only enters the preconditioner: implicit midpoint + PCG(tol 1e-13), 40 steps, h = 0.2 ===")
    Gam = 0.3 * np.eye(N)
    h = 0.2
    A = M0 + 0.5 * h * Gam + 0.25 * h * h * Kold
    Dinv = 1.0 / np.diag(A)
    trajs = {}
    for name, Pn in caches.items():
        Ac = Pn.T @ A @ Pn
        Acp = np.linalg.pinv(Ac, rcond=1e-14)
        Bfun = lambda r_, Pn=Pn, Acp=Acp: Dinv * r_ + Pn @ (Acp @ (Pn.T @ r_))
        ph, vv = phi.copy(), v.copy()
        its = 0
        Ls = [0.5 * vv @ M0 @ vv + 0.5 * ph @ Kold @ ph]
        for k in range(40):
            rhs = (M0 - 0.5 * h * Gam - 0.25 * h * h * Kold) @ vv - h * Kold @ ph
            vn, it = pcg(A, rhs, Bfun)
            its += it
            ph = ph + 0.5 * h * (vv + vn)
            vv = vn
            Ls.append(0.5 * vv @ M0 @ vv + 0.5 * ph @ Kold @ ph)
        trajs[name] = (ph, its, np.max(np.diff(Ls)))
    ref = trajs["orthonormal (Euclidean Stiefel)"][0]
    for name, (ph, its, mx) in trajs.items():
        print(f"  {name:34s}: PCG iterations {its:5d}; |phi_40 - phi_40(ref)| = {np.linalg.norm(ph - ref):.1e};"
              f" max per-step change of quadratic L = {mx:.1e}")

    print("=== H3: two-level telescoping refresh ===")
    m1, m2 = 16, 4
    P1 = rng.standard_normal((N, m1))
    P2 = rng.standard_normal((m1, m2))
    P2[:, -1] = 0
    M1 = P1.T @ M0 @ P1
    c1 = pinv_M(P1, M0h) @ phi
    r0 = phi - P1 @ c1
    c2 = pinv_M(P2, spd_sqrt(M1)) @ c1
    r1 = c1 - P2 @ c2
    rec = P1 @ (P2 @ c2 + r1) + r0
    print(f"  reconstruct |P1(P2 c2 + r1) + r0 - phi|_inf = {np.abs(rec - phi).max():.1e} (stored totals: exactly 0)")

    print("=== H4: 6B Schur-complement statement ===")
    Nb, mb = 12, 4
    Bm = rng.standard_normal((Nb, Nb))
    M0b = np.eye(Nb) + Bm @ Bm.T / Nb
    P = rng.standard_normal((Nb, mb))
    Qinv = rng.standard_normal((mb, mb)) + 2 * np.eye(mb)
    PQ = P @ Qinv                                   # same range, different basis
    A_ = lambda PP: np.hstack([PP, np.eye(Nb)])
    Mc = np.eye(mb) * 1.5

    def metrics(PP):
        Aw = A_(PP)
        pull = Aw.T @ M0b @ Aw
        blk = np.block([[Mc, np.zeros((mb, Nb))], [np.zeros((Nb, mb)), M0b]])
        return Aw, pull, blk

    for label, MMfun in (("pullback A^T M0 A", 1), ("block-diag diag(M_c, M0) (Formulation-B-like)", 2)):
        Aw, pull, blk = metrics(P)
        MM = pull if MMfun == 1 else blk
        Mcc, Mcf, Mff = MM[:mb, :mb], MM[:mb, mb:], MM[mb:, mb:]
        S = Mcc - Mcf @ np.linalg.solve(Mff, Mcf.T)
        kerA = np.vstack([np.eye(mb), -P])         # columns span ker A
        worst = 0.0
        for _ in range(20):
            w = rng.standard_normal(mb + Nb)
            nvec = kerA @ rng.standard_normal(mb)
            dK = 0.5 * (w + nvec) @ MM @ (w + nvec) - 0.5 * w @ MM @ w
            worst = max(worst, abs(dK))
        print(f"  {label:46s}: ||S||_2 = {np.linalg.norm(S, 2):.2e}, ||MM ker A|| = {np.linalg.norm(MM @ kerA):.2e},"
              f" max |coordinate work of a re-split| = {worst:.2e}")
    # effective mass of the relaxed split
    Meff = lambda PP: np.linalg.inv(PP @ np.linalg.solve(Mc, PP.T) + np.linalg.inv(M0b))
    print(f"  block-diag: M_eff^-1 = M0^-1 + P Mc^-1 P^T; ||M_eff(P) - M_eff(PQ)|| = {np.linalg.norm(Meff(P) - Meff(PQ)):.3f}"
          f" (same range!), ||M_eff(P) - M0|| = {np.linalg.norm(Meff(P) - M0b):.3f}; pullback: M_eff = M0 for every P")
    # physical trajectories with dynamic redundant coordinates under the block-diagonal metric
    Kb = np.eye(Nb) * 2 + 0.3 * (lambda X: X + X.T)(rng.standard_normal((Nb, Nb)))
    Kb = Kb @ Kb.T / Nb + np.eye(Nb)
    phi0 = rng.standard_normal(Nb)
    v0 = rng.standard_normal(Nb)

    def traj_blk(PP, T=5.0, hh=1e-3):
        Aw = A_(PP)
        MM = np.block([[Mc, np.zeros((mb, Nb))], [np.zeros((Nb, mb)), M0b]])
        Pp = pinv_M(PP, spd_sqrt(M0b))
        w = np.concatenate([Pp @ phi0, phi0 - PP @ (Pp @ phi0)])
        wd = np.concatenate([Pp @ v0, v0 - PP @ (Pp @ v0)])
        MMinv = np.linalg.inv(MM)
        f = lambda w_: -MMinv @ (Aw.T @ (Kb @ (Aw @ w_)))
        for _ in range(int(T / hh)):          # velocity Verlet on the redundant coordinates
            wd = wd + 0.5 * hh * f(w)
            w = w + hh * wd
            wd = wd + 0.5 * hh * f(w)
        return Aw @ w

    def traj_phys(T=5.0, hh=1e-3):
        ph, vv = phi0.copy(), v0.copy()
        Minv = np.linalg.inv(M0b)
        for _ in range(int(T / hh)):
            vv = vv - 0.5 * hh * Minv @ (Kb @ ph)
            ph = ph + hh * vv
            vv = vv - 0.5 * hh * Minv @ (Kb @ ph)
        return ph

    a, b, c = traj_blk(P), traj_blk(PQ), traj_phys()
    print(f"  dynamic redundant coordinates, block-diag metric: |phi_tot(T=5; P) - phi_tot(T=5; PQ)| = {np.linalg.norm(a - b):.3f},"
          f" |phi_tot(P) - fine-only physics| = {np.linalg.norm(a - c):.3f} (|phi| ~ {np.linalg.norm(c):.2f})")


if __name__ == "__main__":
    main()
