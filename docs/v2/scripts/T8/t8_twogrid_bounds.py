"""Chapter 8, Theorem 8.5 / Corollary 8.6 / Proposition 8.7 / Theorem 8.9 / Lemma 8.10: adversarial checks of the two-grid statements.

 (0) exact symbolic identities T^2 = s^2 I, C^T C = I, C^T T C = (s^2/(2 sqrt2)) I (sympy);
 (1) rank-one closed form R(t) against the dense 4x4 block-symbol two-grid operator at random
     (theta, delta, omega, nu), including adversarial corners (delta -> 0, omega*lam_max -> 1, t -> 0, 1);
 (2) R(t) <= (sigma_L + sigma_H)/2 <= (rho_bare + (1 - omega lam_max)^{2 nu})/2 when omega*lam_max <= 1
     (random sampling + bounded optimisation of the gap; equality R = (sigma_L+sigma_H)/2 exactly at t = 0);
     what fails when omega*lam_max > 1;
 (3) weak-approximation constant C(t) = b^2/lam_lo + a^2/lam_hi <= 1/(2 sqrt 2) (symbol check) and the resulting
     Xu-Zikatanov bound >= exact value;
 (4) D14: every orthonormal coarse space built from non-overlapping 2x2 aggregates with block rank <= d_h has
     rho_TG >= 2 rho_bare - 1 (= 0.988824 at delta = 0.01), i.e. kappa_cyc <= 2.006; static constant vectors and the
     converged 1-slot space give exactly rho_bare (kappa_cyc = 1.000); random and optimised 1-slot spaces.
 (5) Lemma 8.10: rho_W >= rho_TG for the symmetric W-cycle (gamma = 2) of t8_mg.Hierarchy.
Run: OMP_NUM_THREADS=1 python3 -I t8_twogrid_bounds.py
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # write nothing next to the scripts or into cwd
import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import minimize, minimize_scalar
from t8_common import SQ2, P1, P2, A_scalar, P_canonical, block_sites, kron_I, blockdiag_gauge, R_of_t, rho_TG_formula
from t8_mg import Hierarchy

rng = np.random.default_rng(808)
C = np.stack([P1, P2], 1)


def T_symbol(th):
    al, be = 1 + np.exp(-1j * th[0]), 1 + np.exp(-1j * th[1])
    return np.array([[0, al, be, 0], [np.conj(al), 0, 0, -be], [np.conj(be), 0, 0, al], [0, -np.conj(be), np.conj(al), 0]])


def tg_symbol(th, delta, omega, nu):
    """A-norm of the block-symbol two-grid operator S^nu (I - C (C*AC)^{-1} C* A) S^nu at block momentum theta."""
    A = (2 * SQ2 + delta) * np.eye(4) - T_symbol(th)
    S = np.linalg.matrix_power(np.eye(4) - omega * A, nu)
    E = S @ (np.eye(4) - C @ np.linalg.solve(C.T @ A @ C, C.T @ A)) @ S
    Ah = sla.sqrtm(A)
    M = Ah @ E @ np.linalg.inv(Ah)          # Euclidean image of E; Hermitian because E is A-self-adjoint
    M = (M + M.conj().T) / 2
    ev = np.linalg.eigvalsh(M)
    return ev.max(), ev.min()


def wap_symbol(th, delta):
    A = (2 * SQ2 + delta) * np.eye(4) - T_symbol(th)
    Q = np.eye(4) - C @ C.T
    Aih = np.linalg.inv(sla.sqrtm(A))
    return np.linalg.eigvalsh(Aih @ Q @ Aih).max()


def t_of(th):
    return np.sqrt(np.cos(th[0] / 2) ** 2 + np.cos(th[1] / 2) ** 2) / SQ2


def parts(t, delta, omega, nu):
    lo, hi = delta + 2 * SQ2 * (1 - t), delta + 2 * SQ2 * (1 + t)
    return (1 - omega * lo) ** (2 * nu), (1 - omega * hi) ** (2 * nu), lo, hi


print("=== (0) exact symbolic block-symbol identities (sympy) ===")
import sympy as sy
tx, ty = sy.symbols('theta_x theta_y', real=True)
al_, be_ = 1 + sy.exp(-sy.I * tx), 1 + sy.exp(-sy.I * ty)
Ts = sy.Matrix([[0, al_, be_, 0], [sy.conjugate(al_), 0, 0, -be_], [sy.conjugate(be_), 0, 0, al_], [0, -sy.conjugate(be_), sy.conjugate(al_), 0]])
c8_, s8_ = sy.cos(sy.pi / 8), sy.sin(sy.pi / 8)
Cs = (sy.Matrix([c8_, s8_, c8_, s8_]) / sy.sqrt(2)).row_join(sy.Matrix([s8_, c8_, -s8_, -c8_]) / sy.sqrt(2))
s2_ = 2 * (sy.cos(tx) + sy.cos(ty) + 2)                    # = 4 cos^2(theta_x/2) + 4 cos^2(theta_y/2)
simp = lambda e: sy.simplify(sy.expand_complex(sy.expand(e)))
print(f"  T^2 - s^2 I = {(Ts * Ts - s2_ * sy.eye(4)).applyfunc(simp)}")
print(f"  C^T C - I = {(Cs.T * Cs - sy.eye(2)).applyfunc(sy.simplify)}")
print(f"  C^T T C - s^2/(2 sqrt2) I = {(Cs.T * Ts * Cs - s2_ / (2 * sy.sqrt(2)) * sy.eye(2)).applyfunc(simp)}")
print("  => C^T Pi_lo C = (1+t)/2 I, coarse symbol = delta + 2sqrt2 (1 - t^2) = delta + (4 - 2cos theta_x - 2cos theta_y)/(2 sqrt2)")

print("\n=== (1) closed form R(t) vs dense block-symbol two-grid norm ===")
worst, worst_min = 0.0, np.inf
for it in range(6000):
    th = rng.uniform(-np.pi, np.pi, 2)
    if it % 10 == 0:
        th = np.array([0.0, 0.0]) + rng.normal(scale=1e-3, size=2)       # t -> 1
    if it % 10 == 1:
        th = np.array([np.pi, np.pi]) + rng.normal(scale=1e-3, size=2)   # t -> 0
    nu = int(rng.integers(1, 4))
    delta = 10 ** rng.uniform(-10, 0)
    lam_max = delta + 4 * SQ2
    omega = rng.uniform(0.02, 1.0) / lam_max
    if it % 7 == 0:
        omega = (1 - 1e-12) / lam_max                                 # omega*lam_max -> 1
    exact, mn = tg_symbol(th, delta, omega, nu)
    rf = R_of_t(np.array([t_of(th)]), delta, omega, nu)[0]
    worst = max(worst, abs(exact - rf) / max(exact, 1e-300))
    worst_min = min(worst_min, mn)
print(f"  6000 samples (delta in [1e-10, 1], omega*lam_max in [0.02, 1], nu in 1..3): max rel |exact - R(t)| = {worst:.2e};"
      f" min eigenvalue of the Euclidean image = {worst_min:.2e} (E is A-psd: >= 0 up to round-off)")

print("\n=== (2) uniform bound R(t) <= (sigma_L+sigma_H)/2 <= (rho_bare + (1-omega lam_max)^{2nu})/2 under omega*(delta+2sqrt2) <= 1 ===")
print("  (hypothesis of Corollary 8.6: omega*lam_mid <= 1, lam_mid = delta + 2 sqrt2; this allows omega*lam_max up to ~2)")
gap_max, gap_arg, rat_max = -np.inf, None, 0.0
for _ in range(200000):
    t = rng.uniform(0, 1) if rng.uniform() < 0.8 else rng.choice([0.0, 1.0]) + rng.uniform(-1e-6, 1e-6)
    t = min(max(t, 0.0), 1.0)
    nu = int(rng.integers(1, 4))
    delta = 10 ** rng.uniform(-12, 0)
    lam_max = delta + 4 * SQ2
    omega = rng.uniform(1e-3, 1.0) / (delta + 2 * SQ2)
    sL, sH, lo, hi = parts(t, delta, omega, nu)
    R = R_of_t(np.array([t]), delta, omega, nu)[0]
    g = R - (sL + sH) / 2
    if g > gap_max:
        gap_max, gap_arg = g, (t, delta, omega * lam_max, nu)
    bound = ((1 - omega * delta) ** (2 * nu) + (1 - omega * lam_max) ** (2 * nu)) / 2
    rat_max = max(rat_max, R / bound)
print(f"  random (2e5): max [R - (sL+sH)/2] = {gap_max:.3e} at (t, delta, omega lam_max, nu) = "
      f"({gap_arg[0]:.3e}, {gap_arg[1]:.2e}, {gap_arg[2]:.4f}, {gap_arg[3]}); max R / final bound = {rat_max:.8f}")
best = -np.inf
for nu in (1, 2, 3):
    for start in range(30):
        x0 = np.array([rng.uniform(0, 1), rng.uniform(-12, 0), rng.uniform(0.05, 1)])

        def negf(x, nu=nu):
            t = np.clip(x[0], 0, 1); delta = 10 ** np.clip(x[1], -14, 0); lam_max = delta + 4 * SQ2
            omega = np.clip(x[2], 1e-4, 1.0) / (delta + 2 * SQ2)
            R = R_of_t(np.array([t]), delta, omega, nu)[0]
            bound = ((1 - omega * delta) ** (2 * nu) + (1 - omega * lam_max) ** (2 * nu)) / 2
            return -(R - bound)
        res = minimize(negf, x0, method='Nelder-Mead', options=dict(xatol=1e-12, fatol=1e-15, maxiter=4000))
        best = max(best, -res.fun)
print(f"  Nelder-Mead (90 starts) max [R(t) - (rho_bare + (1-omega lam_max)^(2nu))/2] = {best:.3e}  (must be <= 0)")
o, n2 = 0.14, 2
print(f"  omega = 0.14, nu = 2: sup_(delta > 0) bound = (1 + (1 - 4 sqrt2 * 0.14)^4)/2 = {(1 + (1 - 4 * SQ2 * o) ** 4) / 2:.6f};"
      f" rho_inf(delta) -> this value as delta -> 0 (t -> 1):")
for d in [1e-2, 1e-4, 1e-6, 1e-8]:
    r = minimize_scalar(lambda t: -R_of_t(np.array([t]), d, o, n2)[0], bounds=(0, 1), method='bounded', options=dict(xatol=1e-13))
    print(f"    delta = {d:.0e}: max_t R(t) = {-r.fun:.8f} at t = {r.x:.8f}")
viol = []
for om in [0.20, 0.25, 0.30, 0.34, 0.36, 0.40]:
    d = 0.01; lam_max = d + 4 * SQ2
    ts = np.linspace(0, 1, 200001)
    Rv = R_of_t(ts, d, om, 2)
    sL, sH, _, _ = parts(ts, d, om, 2)
    viol.append((om, om * lam_max, Rv.max(), ((1 - om * d) ** 4 + (1 - om * lam_max) ** 4) / 2, (Rv - (sL + sH) / 2).max()))
print("  omega*lam_max > 1 (allowed while omega*(delta+2sqrt2) <= 1, i.e. omega <= 0.3524) and beyond, delta = 0.01, nu = 2:")
for om, ol, rmax, b, gm in viol:
    print(f"    omega = {om:.2f} (omega lam_max = {ol:.3f}, omega (delta+2sqrt2) = {om*(0.01+2*SQ2):.3f}): rho_inf = {rmax:.6f},"
          f" (rho_bare+(1-omega lam_max)^4)/2 = {b:.6f}, max_t[R - (sL+sH)/2] = {gm:+.3e}")

print("\n=== (3) weak approximation constant and the Xu-Zikatanov bound ===")
wm = 0.0
for _ in range(3000):
    th = rng.uniform(-np.pi, np.pi, 2); d = 10 ** rng.uniform(-10, 0)
    t = t_of(th); lo, hi = d + 2 * SQ2 * (1 - t), d + 2 * SQ2 * (1 + t)
    cf = (1 - t) / (2 * lo) + (1 + t) / (2 * hi)
    cs = wap_symbol(th, d)
    wm = max(wm, abs(cs - cf) / cs)
print(f"  symbol check: max rel |C_symbol - [b^2/lam_lo + a^2/lam_hi]| = {wm:.2e}")
ts = np.linspace(0, 1, 100001)
for d in [1.0, 1e-2, 1e-4, 1e-8, 0.0]:
    lo, hi = d + 2 * SQ2 * (1 - ts), d + 2 * SQ2 * (1 + ts)
    with np.errstate(divide='ignore', invalid='ignore'):
        cw = np.where(lo > 0, (1 - ts) / (2 * lo), 0.0) + (1 + ts) / (2 * hi)
    lam_max = d + 4 * SQ2
    xz = 1 - (1 - (1 - 0.14 * lam_max) ** 4) / (lam_max * np.nanmax(cw))
    ex = R_of_t(ts[ts < 1], d, 0.14, 2).max() if d > 0 else float('nan')
    print(f"  delta = {d:7.1e}: sup_t C(t) = {np.nanmax(cw):.8f} (1/(2sqrt2) = {1/(2*SQ2):.8f}); XZ bound {xz:.6f} >= exact rho_inf {ex:.6f}")

print("\n=== (4) D14: coarse spaces of block rank <= d_h per 2x2 aggregate ===")
OM, NU, DELTA = 0.14, 2, 0.01
rho_bare = (1 - OM * DELTA) ** (2 * NU)
lowb = 2 * rho_bare - 1
print(f"  rho_bare = {rho_bare:.6f}; Theorem bound rho_TG >= 2 rho_bare - 1 = {lowb:.6f}; kappa_cyc <= ln(2rho_bare-1)/ln rho_bare = "
      f"{np.log(lowb)/np.log(rho_bare):.4f}")


def rho_tg_dense(A, P):
    n = A.shape[0]
    S = np.linalg.matrix_power(np.eye(n) - OM * A, NU)
    AP = A @ P
    Bm = S @ (A - AP @ np.linalg.solve(P.T @ AP, AP.T)) @ S
    return sla.eigh((Bm + Bm.T) / 2, A, eigvals_only=True).max()


def assemble(L, dh, blocks_P):
    """Block-diagonal orthonormal P from per-block (4 dh x r) matrices, dofs ordered site-major (site*dh + comp)."""
    groups = block_sites(L)
    rows, cols, vals = [], [], []
    c0 = 0
    for g, PB in zip(groups, blocks_P):
        dofs = np.array([s * dh + k for s in g for k in range(dh)])
        r = PB.shape[1]
        for j in range(r):
            rows += list(dofs); cols += [c0 + j] * len(dofs); vals += list(PB[:, j])
        c0 += r
    return sp.csr_matrix((vals, (rows, cols)), shape=(L * L * dh, c0)).toarray()


def capture_min(P, G):
    Mc = G.T @ P @ P.T @ G
    return np.linalg.eigvalsh((Mc + Mc.T) / 2).min()


for L, dh, scr in [(8, 1, False), (12, 1, False), (8, 2, True)]:
    A = kron_I(A_scalar(L, DELTA), dh)
    if scr:
        Gg = blockdiag_gauge(L, dh, rng)
        A = Gg @ A @ Gg.T
    A = A.toarray()
    w, V = np.linalg.eigh(A)
    Gs = V[:, :2 * dh]
    nb = len(block_sites(L))
    print(f"  -- L = {L}, d_h = {dh}, {'scrambled SO(2) gauge' if scr else 'Landau gauge'}; ground eigenvalue spread "
          f"{w[2*dh-1]-w[0]:.1e}, gap to next {w[2*dh]-w[2*dh-1]:.4f} --")
    # block Gram of the ground space
    gram_dev = 0.0
    for g in block_sites(L):
        dofs = np.array([s * dh + k for s in g for k in range(dh)])
        Gb = Gs[dofs].T @ Gs[dofs]
        gram_dev = max(gram_dev, np.abs(Gb - (4 / L ** 2) * np.eye(2 * dh)).max())
    print(f"     block Gram of ground space: max |G_B - (4/L^2) I| = {gram_dev:.1e}")
    # static constant vectors (1,1,1,1)/2 (x) I_dh
    Pst = assemble(L, dh, [np.kron(np.ones((4, 1)) / 2, np.eye(dh))] * nb)
    print(f"     static constant-vector coarsening: rho_TG = {rho_tg_dense(A, Pst):.8f} (rho_bare {rho_bare:.8f}),"
          f" min capture of ground space {capture_min(Pst, Gs):.2e}")
    # converged 1-slot: first d_h ground vectors restricted blockwise
    blocksP = []
    for g in block_sites(L):
        dofs = np.array([s * dh + k for s in g for k in range(dh)])
        Q, _ = np.linalg.qr(Gs[dofs, :dh]); blocksP.append(Q)
    P1s = assemble(L, dh, blocksP)
    print(f"     converged 1-slot (span of d_h ground vectors, block-QR): rho_TG = {rho_tg_dense(A, P1s):.8f},"
          f" min capture {capture_min(P1s, Gs):.2e}")
    # checkerboard 1-slot: alternate the two halves of the ground space between neighbouring blocks
    blocksP = []
    for ib, g in enumerate(block_sites(L)):
        dofs = np.array([s * dh + k for s in g for k in range(dh)])
        bx, by = divmod(ib, L // 2)
        half = Gs[dofs, :dh] if (bx + by) % 2 == 0 else Gs[dofs, dh:2 * dh]
        Q, _ = np.linalg.qr(half); blocksP.append(Q)
    Pcb = assemble(L, dh, blocksP)
    r_cb = rho_tg_dense(A, Pcb)
    print(f"     checkerboard 1-slot: rho_TG = {r_cb:.8f} (bound {lowb:.6f}), min capture {capture_min(Pcb, Gs):.4f},"
          f" kappa_cyc = {np.log(r_cb)/np.log(rho_bare):.4f}")
    # random block-rank-d_h spaces
    rr = []
    for _ in range(60 if L == 8 else 20):
        bl = [np.linalg.qr(rng.standard_normal((4 * dh, dh)))[0] for _ in range(nb)]
        P = assemble(L, dh, bl)
        rr.append((rho_tg_dense(A, P), capture_min(P, Gs)))
    rr = np.array(rr)
    print(f"     random block-rank-{dh} spaces ({len(rr)}): min rho_TG = {rr[:,0].min():.8f}, max min-capture = {rr[:,1].max():.4f}"
          f" (<= 1/2 required)")
    # optimised translation-invariant and 2-periodic 1-slot spaces (scalar, L = 8 only: cost)
    if dh == 1 and L == 8:
        def build(x, period):
            vs = []
            for k in range(period):
                v = x[4 * k:4 * k + 4]; vs.append((v / np.linalg.norm(v))[:, None])
            bl = []
            for ib in range(nb):
                bx, by = divmod(ib, L // 2)
                bl.append(vs[(bx + by) % period] if period == 2 else vs[0])
            return assemble(L, 1, bl)
        bestv = np.inf
        for period in (1, 2):
            for st in range(6):
                x0 = rng.standard_normal(4 * period)
                res = minimize(lambda x: rho_tg_dense(A, build(x, period)), x0, method='Nelder-Mead',
                               options=dict(maxiter=1500, xatol=1e-10, fatol=1e-13))
                bestv = min(bestv, res.fun)
        print(f"     Nelder-Mead over translation-invariant and checkerboard 1-slot spaces (12 starts): min rho_TG = {bestv:.8f}"
              f" (bound {lowb:.6f}; margin {bestv - lowb:.2e})")

print("\n=== (5) Lemma 8.10: rho_W >= rho_TG (symmetric W-cycle, gamma = 2) ===")
for L in [8, 16, 32]:
    for delta in [0.01, 1.0 / L ** 2]:
        H = Hierarchy(L, delta, smoother='scaled')
        rW = H.rho_W()
        rT = rho_TG_formula(L, delta)[0]
        print(f"  L={L:3d} delta={delta:.2e}: rho_W = {rW:.6f} >= rho_TG = {rT:.6f}: {rW >= rT - 1e-10}", flush=True)
