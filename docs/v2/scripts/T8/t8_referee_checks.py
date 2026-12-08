"""Chapter 8, referee checks (adversarial) added in the review of the chapter draft.

(1) Corollary 8.6 on its admissible range 0 < delta <= 1/omega - 2 sqrt2 (= 4.3144 for omega = 0.14):
      rho_inf(delta) <= B1(delta) := (rho_bare + (1 - omega lam_max)^{2 nu}) / 2 <= 0.500937   (sup at delta -> 0),
    whereas B2(delta) := (1 + (1 - omega lam_max)^{2 nu}) / 2 is NOT bounded by 0.5009 on that range (0.512 at the end).
(2) Theorem 8.14 (i)(ii): Davis-Kahan applied to K directly (eigenvectors are shift invariant):
      eps_K = ||K_1 - K_0|| <= 4 max_e ||dU_e||   (block Schur test),   sin Theta <= eps_K / (Delta_g - eps_K);
    compared with the A-form (re-shifted operators, eps_A <= 2 eps_K).  Random, coherent and staggered link drifts,
    plus the extremal rank-2 perturbation that rotates the ground space towards the next eigenvector (near equality).
(3) Theorem 8.14 (iii): one step of filtered subspace iteration, tan Theta(p(A) X, W) <= gamma tan Theta(X, W),
    gamma = max_high |p| / min_low |p|: random SPD matrices, random polynomials and Chebyshev filters, random X,
    plus the extremal X (equality case).
(4) Proposition 8.18: Gershgorin bound for lambda_max of the hybrid cell,
      lambda_max(M^-1 K) <= max( (8 + 6 eta) w0 / tau0^2 , (2 eta + 8 h) w0 / (s_mu tau0^2) ),  h = 1 with slot-1 horizontal edges.
(5) Proposition 8.12 (mechanism): piecewise-constant 2x2 aggregation with weights 1/2 gives exactly
      P_agg^T Delta_M P_agg = Delta_{M/2} / 2   (flat periodic 5-point Laplacian),
    hence the ideal hierarchy has A_z = delta I + 2^{-z} Delta_{L/2^z} / sqrt2 (x) I_2 for z >= 1 (checked on t8_mg.Hierarchy).
(6) Proposition 8.22: scaling family extended by the site potential V (p_V) and the chiral flux (p_chi);
    pyramid levels: matter-wave coefficient k(z) a_z^2 / m(z) is z-independent iff alpha_tau = ln 2;
    at alpha_tau = ln 2 the volume-matched pyramid has lambda_2 = Theta(L^-2) (Theorem 8.16 (ii)), checked numerically.
Run: OMP_NUM_THREADS=1 python3 -I t8_referee_checks.py
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # write nothing next to the scripts or into cwd
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.linalg as sla
import sympy as smp
from t8_common import (SQ2, LAM1, R_of_t, rho_inf_formula, K0_scalar, flat_laplacian, piflux_links_dh, K0_from_links,
                       pyramid)
from t8_mg import Hierarchy, agg_P

OMEGA, NU = 0.14, 2
rng = np.random.default_rng(8008)
T0 = time.time()

# ------------------------------------------------------------------------------------------------ (1)
print("=== (1) Corollary 8.6 on 0 < delta <= 1/omega - 2 sqrt2 ===")
dmax = 1 / OMEGA - 2 * SQ2
deltas = np.concatenate([np.logspace(-9, 0, 120), np.linspace(1.0, dmax, 200)])
worst_gap, B1max, B2max, B2arg = -np.inf, -np.inf, -np.inf, None
for d in deltas:
    lam_max = d + 4 * SQ2
    r, _ = rho_inf_formula(d, OMEGA, NU, n=40001)
    b1 = ((1 - OMEGA * d) ** (2 * NU) + (1 - OMEGA * lam_max) ** (2 * NU)) / 2
    b2 = (1 + (1 - OMEGA * lam_max) ** (2 * NU)) / 2
    worst_gap = max(worst_gap, r - b1)
    B1max = max(B1max, b1)
    if b2 > B2max:
        B2max, B2arg = b2, d
print(f"  {len(deltas)} values of delta in [1e-9, {dmax:.4f}]: max(rho_inf - B1) = {worst_gap:.3e} (<= 0 required)")
print(f"  sup B1 = {B1max:.6f} (limit delta->0: {(1 + (1 - 4 * SQ2 * OMEGA) ** 4) / 2:.6f});"
      f"  sup B2 = {B2max:.6f} at delta = {B2arg:.4f}  (so the 0.5009 bound must be quoted for B1, not B2)")
for d in [5.0, 6.0, 8.0]:
    lam_max = d + 4 * SQ2
    r, _ = rho_inf_formula(d, OMEGA, NU, n=40001)
    b1 = ((1 - OMEGA * d) ** (2 * NU) + (1 - OMEGA * lam_max) ** (2 * NU)) / 2
    print(f"  outside the range, delta = {d:.1f} (omega lam_max = {OMEGA*lam_max:.3f}): rho_inf = {r:.6f}, B1 = {b1:.6f}")

# ------------------------------------------------------------------------------------------------ (2)
print("\n=== (2) Davis-Kahan on K vs on the re-shifted A (d_h = 4, uniform pi-flux, dense) ===")
DH = 4


def gap_formula(L):
    return 2 * SQ2 - 2 * np.sqrt(1 + np.cos(2 * np.pi / L) ** 2)


def sin_theta(V, W):
    s = np.linalg.svd(W.T @ V, compute_uv=False)
    return float(np.sqrt(max(0.0, 1 - s.min() ** 2)))


def drifted(L, eps, kind, rng):
    Ux, Uy = piflux_links_dh(L, DH)
    out, dUmax = [], 0.0
    Xc = rng.standard_normal((DH, DH)); Xc = (Xc - Xc.T) / 2; Xc /= np.linalg.norm(Xc, 2)
    for U in (Ux, Uy):
        if kind == 'random':
            G = rng.standard_normal((L * L, DH, DH)); X = (G - np.transpose(G, (0, 2, 1))) / 2
            X /= np.linalg.norm(X, 2, axis=(1, 2))[:, None, None]
        else:
            X = np.broadcast_to(Xc, (L * L, DH, DH)).copy()
            if kind == 'staggered':
                xs, ys = np.meshgrid(np.arange(L), np.arange(L), indexing='ij')
                X *= (((-1.0) ** (xs + ys)).ravel())[:, None, None]
        R = np.array([sla.expm(eps * Xi) for Xi in X])
        dUmax = max(dUmax, max(np.linalg.norm(Ri - np.eye(DH), 2) for Ri in R))
        out.append(np.einsum('xyab,xybc->xyac', U, R.reshape(L, L, DH, DH)))
    return out, dUmax


print("  columns: L kind eps | Delta_g | eps_K, 4 max||dU||, ratio | eps_A | sin Theta | DK bound on K | DK bound on A | sinT/boundK")
maxratio = 0.0
for L in [8, 12, 16]:
    K0 = K0_from_links(*piflux_links_dh(L, DH)).toarray()
    w0, Q0 = np.linalg.eigh(K0)
    k = 2 * DH
    V0 = Q0[:, :k]
    Dg = w0[k] - w0[k - 1]
    for kind in ['random', 'coherent', 'staggered']:
        for eps in [0.002, 0.01, 0.04]:
            (Ux, Uy), dUmax = drifted(L, eps, kind, rng)
            K1 = K0_from_links(Ux, Uy).toarray()
            w1, Q1 = np.linalg.eigh(K1)
            V1 = Q1[:, :k]
            E = K1 - K0
            epsK = float(np.abs(np.linalg.eigvalsh(E)).max())
            epsA = float(np.abs(np.linalg.eigvalsh(E - (w1[0] - w0[0]) * np.eye(E.shape[0]))).max())
            s = sin_theta(V0, V1)
            bK = epsK / (Dg - epsK) if epsK < Dg else np.inf
            bA = epsA / (Dg - epsA) if epsA < Dg else np.inf
            if np.isfinite(bK):
                maxratio = max(maxratio, s / bK)
            print(f"  L={L:3d} {kind:9s} eps={eps:.3f} | {Dg:.5f} | {epsK:.4e} {4*dUmax:.4e} {epsK/(4*dUmax):.3f} | {epsA:.4e} |"
                  f" {s:.4e} | {bK:9.4f} | {bA:9.4f} | {s/bK if np.isfinite(bK) else float('nan'):.4f}", flush=True)
    # extremal symmetric perturbation: E = e (w g^T + g w^T), g in V0, w the (k+1)-th eigenvector
    g, wv = Q0[:, 0], Q0[:, k]
    for e in [1e-4 * Dg, 1e-2 * Dg, 0.2 * Dg, 0.45 * Dg]:
        E = e * (np.outer(wv, g) + np.outer(g, wv))
        w1, Q1 = np.linalg.eigh(K0 + E)
        s = sin_theta(V0, Q1[:, :k])
        bK = e / (Dg - e)
        maxratio = max(maxratio, s / bK)
        print(f"  L={L:3d} extremal rank-2, ||E|| = {e:.3e} = {e/Dg:.4f} Delta_g: sin Theta = {s:.6e}, DK bound = {bK:.6e}, ratio = {s/bK:.6f}")
print(f"  max over all cases of sin Theta / (eps_K/(Delta_g - eps_K)) = {maxratio:.6f} (<= 1 required)")
print("  admissible drift for the K-form (max||dU|| < Delta_g/8) vs the A-form (Delta_g/16):")
for L in [8, 12, 16, 32, 64, 128]:
    print(f"    L={L:4d}: Delta_g = {gap_formula(L):.6e}, Delta_g/8 = {gap_formula(L)/8:.3e} (= {gap_formula(L)*L*L/8:.3f}/L^2),"
          f" Delta_g/16 = {gap_formula(L)/16:.3e}")

# ------------------------------------------------------------------------------------------------ (3)
print("\n=== (3) tan Theta bound for one filtered subspace-iteration step ===")


def tan_theta(X, W, Wp):
    return float(np.linalg.norm((Wp.T @ X) @ np.linalg.inv(W.T @ X), 2))


def cheb_poly(lam, a, b, m):
    """T_m((b + a - 2 lam)/(b - a)): degree-m Chebyshev polynomial of the interval [a, b], evaluated anywhere."""
    y = (b + a - 2 * lam) / (b - a)
    return np.polynomial.chebyshev.chebval(y, [0.0] * m + [1.0])


worst = 0.0
for trial in range(3000):
    n = int(rng.integers(8, 40)); k = int(rng.integers(1, min(6, n - 1)))
    lam_low = np.sort(rng.uniform(0, 0.3, k)); lam_high = np.sort(rng.uniform(0.3 + rng.uniform(0.001, 0.5), 6, n - k))
    lam = np.concatenate([lam_low, lam_high])
    Q, _ = np.linalg.qr(rng.standard_normal((n, n)))
    W, Wp = Q[:, :k], Q[:, k:]
    if trial % 2 == 0:
        m = int(rng.integers(1, 12)); a = float(rng.uniform(lam_low.max(), lam_high.min() + 1.0)); b = float(lam_high.max())
        pv = cheb_poly(lam, a, b, m)
    else:
        coef = rng.standard_normal(int(rng.integers(2, 8)))
        pv = np.polyval(coef, lam)
    if np.abs(pv[:k]).min() < 1e-8:
        continue
    gamma = np.abs(pv[k:]).max() / np.abs(pv[:k]).min()
    X = rng.standard_normal((n, k))
    if abs(np.linalg.det(W.T @ X)) < 1e-10:
        continue
    pA = (Q * pv) @ Q.T
    t0, t1 = tan_theta(X, W, Wp), tan_theta(pA @ X, W, Wp)
    worst = max(worst, t1 / (gamma * t0))
print(f"  3000 random trials (random SPD, Chebyshev / random polynomials): max tanT(pX)/(gamma tanT(X)) = {worst:.6f} (<= 1)")
# extremal case: X = [w_min + s * h_max, other low vectors]
n, k = 20, 3
lam = np.concatenate([[0.01, 0.05, 0.1], np.linspace(0.4, 5.0, n - k)])
Q, _ = np.linalg.qr(rng.standard_normal((n, n)))
W, Wp = Q[:, :k], Q[:, k:]
pv = cheb_poly(lam, 0.4, 5.0, 6)
imin = int(np.argmin(np.abs(pv[:k]))); imax = k + int(np.argmax(np.abs(pv[k:])))
gamma = np.abs(pv[k:]).max() / np.abs(pv[:k]).min()
X = W.copy(); X[:, imin] = W[:, imin] + 0.3 * Q[:, imax]
pA = (Q * pv) @ Q.T
print(f"  extremal X: ratio = {tan_theta(pA @ X, W, Wp) / (gamma * tan_theta(X, W, Wp)):.12f} (= 1: the bound is attained)")

# ------------------------------------------------------------------------------------------------ (4)
print("\n=== (4) Proposition 8.18: Gershgorin bound for lambda_max of the hybrid cell (free base, alpha_tau = 0) ===")


def slot1_blocks(L, eps_kind, s_mu, horiz, eta, w0=1.0, tau0=1.0):
    """Copy of t8_pyramid_hybrid.slot1_blocks with eta as an argument."""
    Z = int(round(np.log2(L))) + 1
    offs0 = []; n0 = 0
    for z in range(Z):
        offs0.append(n0); n0 += (L >> z) ** 2
    offs1 = {}; n1 = 0
    for z in range(1, Z):
        offs1[z] = n1; n1 += (L >> z) ** 2
    rows, cols, vals = [], [], []
    a = np.zeros(n1); mu = np.zeros(n1)
    hI, hJ, hW = [], [], []
    for zP in range(1, Z):
        LP = L >> zP; Lc = L >> (zP - 1)
        X, Y = np.meshgrid(np.arange(LP), np.arange(LP), indexing='ij'); X = X.ravel(); Y = Y.ravel()
        pid = offs1[zP] + X * LP + Y
        a[pid] = eta * 4.0 ** zP * w0
        mu[pid] = s_mu * 4.0 ** zP * tau0 ** 2
        for (dx, dy) in [(0, 0), (0, 1), (1, 0), (1, 1)]:
            e = (1.0 if dy == 0 else -1.0) if eps_kind == 'stripe' else (1.0 if (dx + dy) % 2 == 0 else -1.0)
            cid = offs0[zP - 1] + (2 * X + dx) * Lc + (2 * Y + dy)
            rows.append(pid); cols.append(cid); vals.append(np.full(pid.size, e / 4.0))
        if horiz and LP > 1:
            for (dx, dy) in [(1, 0), (0, 1)]:
                m = (X + dx < LP) & (Y + dy < LP)
                hI.append(pid[m]); hJ.append(offs1[zP] + (X[m] + dx) * LP + (Y[m] + dy)); hW.append(np.full(m.sum(), 4.0 ** zP * w0))
    B = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n1, n0))
    if hI:
        I = np.concatenate(hI); J = np.concatenate(hJ); Wt = np.concatenate(hW)
        K1h = sp.csr_matrix((np.concatenate([Wt, Wt, -Wt, -Wt]), (np.concatenate([I, J, I, J]), np.concatenate([I, J, J, I]))), shape=(n1, n1))
    else:
        K1h = sp.csr_matrix((n1, n1))
    return B, a, mu, K1h


viol = 0
for eta in [0.25, 0.5, 1.0, 2.0]:
    for s_mu in [0.25, 1.0, 8.0]:
        for eps_kind in ['stripe', 'checker']:
            for horiz in [False, True]:
                for L in [8, 16, 32]:
                    K0p, M0, lev = pyramid(L, 1.0, eta, 1.0, periodic=False)
                    B, a, mu, K1h = slot1_blocks(L, eps_kind, s_mu, horiz, eta)
                    A = sp.diags(a)
                    K = sp.bmat([[K0p + B.T @ A @ B, -B.T @ A], [-A @ B, A + K1h]]).tocsr()
                    Md = np.concatenate([M0, mu])
                    d = 1 / np.sqrt(Md)
                    Bm = (sp.diags(d) @ K @ sp.diags(d)).tocsc()
                    lmx = float(spla.eigsh(Bm, k=1, which='LA', return_eigenvectors=False, tol=1e-10, maxiter=50000)[0])
                    rowmax = float((np.abs(K).sum(axis=1).A1 / Md).max())
                    bound = max(8 + 6 * eta, (2 * eta + 8 * horiz) / s_mu)
                    ok = lmx <= rowmax + 1e-9 and rowmax <= bound + 1e-9
                    viol += (not ok)
                    if L == 32 and eps_kind == 'stripe':
                        print(f"  eta={eta:4.2f} s_mu={s_mu:5.2f} horiz={horiz!s:5s} L={L}: lambda_max = {lmx:8.4f} <= Gershgorin rows {rowmax:8.4f}"
                              f" <= analytic {bound:8.4f}  {'ok' if ok else 'VIOLATED'}")
print(f"  {4*3*2*2*3} configurations (eta, s_mu, eps, horizontal edges, L = 8/16/32): violations = {viol}")

# ------------------------------------------------------------------------------------------------ (5)
print("\n=== (5) aggregation identity and the coarse operators of the ideal hierarchy ===")
for M in [4, 6, 8, 16, 32]:
    P = agg_P(M, 1)
    D = flat_laplacian(M)
    C = (P.T @ D @ P).toarray()
    target = 0.5 * flat_laplacian(M // 2).toarray()     # for M = 4 the 2 x 2 torus has doubled edges (sum_duplicates)
    print(f"  M={M:3d}: P^T P = I ({np.abs((P.T @ P).toarray() - np.eye(P.shape[1])).max():.1e}),"
          f" max|P^T Delta_M P - Delta_(M/2)/2| = {np.abs(C - target).max():.2e}")
for L, dlt in [(32, 1e-2), (64, 1e-4)]:
    H = Hierarchy(L, dlt, smoother='scaled')
    out = []
    for z in range(1, H.nlev):
        Mz = L >> z
        ev = np.sort(np.linalg.eigvalsh(H.A[z].toarray()))
        ef = np.sort(np.repeat(dlt + 2.0 ** (-z) * np.linalg.eigvalsh(flat_laplacian(Mz).toarray()) / SQ2, 2))
        out.append(f"z={z} ({Mz}x{Mz}): {np.abs(ev - ef).max():.1e}")
    print(f"  L={L}, delta={dlt:g}: max|spec(A_z) - spec(delta + 2^-z Delta/sqrt2 (x) I_2)|: " + "; ".join(out))

# ------------------------------------------------------------------------------------------------ (6)
print("\n=== (6) scaling family with site potential and chiral flux; pyramid-level consistency ===")
pk, pb, pe, pm, pmu, pV, pchi = smp.symbols('p_k p_beta p_eta p_m p_mu p_V p_chi')
conds = [smp.Eq(pm, pk + 2),          # matter wave/diffusion coefficient k a^2 / m_site
         smp.Eq(pe + pb + 2, 0),      # Yang-Mills coefficient eta_U beta a^2
         smp.Eq(pe + pk, 0),          # current coefficient eta_U k / 2
         smp.Eq(pe + pmu, 0),         # anchor coefficient eta_U mu_U / (2 (c_U + 1))
         smp.Eq(pV, pm),              # site potential: V_site / m_site
         smp.Eq(pchi + 1, pm)]        # chiral flux kappa_site * 2a * D phi_dot / m_site
sol = smp.solve(conds, [pm, pb, pe, pmu, pV, pchi], dict=True)[0]
print(f"  family: {sol}")
print(f"  p_k = -2 (per-site normalisation, v1.1 matter sector): { {str(kk): vv.subs(pk, -2) for kk, vv in sol.items()} }"
      "  (p_chi = -1: v1.1's kappa~/(2a) is in the family)")
z, al = smp.symbols('z alpha', real=True)
c2 = 4 ** z * 4 ** z / (4 ** z * smp.exp(2 * al * z))
print(f"  pyramid (D = 2, a_z = 2^z a_0, w(z) ~ 4^z, m(z) = 4^z tau0^2 e^(2 alpha z)): k a^2 / m ~ {smp.simplify(c2)};"
      f" z-independent iff alpha = {smp.solve(smp.Eq(smp.diff(smp.log(c2), z), 0), al)}")
print("  lambda_2 of the volume-matched pyramid at alpha_tau = ln 2 (eta = 0.5, w0 = tau0 = 1, free base):")
for L in [8, 16, 32, 64, 128]:
    K, Md, lev = pyramid(L, 1.0, 0.5, 1.0, periodic=False, alpha_tau=np.log(2.0))
    d = 1 / np.sqrt(Md)
    Bm = (sp.diags(d) @ K @ sp.diags(d)).tocsc()
    w = np.sort(spla.eigsh(Bm, k=2, sigma=-1e-6, which='LM', return_eigenvectors=False, tol=1e-12))
    Z = int(round(np.log2(L))) + 1
    q = np.exp(-2 * np.log(2.0) * (Z - 1))
    lo = 0.5 * np.exp(2 * np.log(2.0)) * (1 - np.exp(-2 * np.log(2.0))) ** 2 * q
    up = 0.5 * q * (np.exp(2 * np.log(2.0)) - q) / (1 - q)
    print(f"    L={L:4d}: lambda_2 = {w[1]:.6e}, lambda_2 L^2 = {w[1]*L*L:.4f}, Thm 8.16(ii) bounds [{lo:.4e}, {up:.4e}]"
          f" {'ok' if lo <= w[1] * (1 + 1e-9) and w[1] <= up * (1 + 1e-9) else 'VIOLATED'}"
          f"; flat L x L lattice (same w0/tau0^2): 2(1-cos(pi/L)) L^2 = {2*(1-np.cos(np.pi/L))*L*L:.4f}", flush=True)
print(f"\n(total {time.time()-T0:.1f}s)")
