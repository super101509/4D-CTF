"""Chapter 8, Section 8.5 (review H36; v2.0 §6 / §10.1 'drift warm start 3.6x-12.2x, fixes the L = 64 stall,
rho_W = 0.4636 after drift').  Numerical checks of the corrected warm-start theorem (Theorem 8.14).

(A) ground-cluster gap Delta_g(L) = lambda_{2 d_h + 1} - lambda_{2 d_h} of uniform pi-flux:
    closed form 2 sqrt2 - 2 sqrt(1 + cos^2(2 pi / L)) vs Lanczos; Delta_g * L^2 -> 2 sqrt2 pi^2.
(B) Davis-Kahan: random so(4) drift U_e -> U_e exp(eps X_e), ||X_e||_2 = 1 (so ||dU_e||_2 = 2 sin(eps/2)).
    eps_A = ||A_1 - A_0||_2 (computed; rigorous bound 8 max||dU_e|| = 4 (block Schur test) + 4 (Weyl, re-shift)), a-priori DK bound eps_A/(Delta_g - eps_A),
    a-posteriori bound ||(A_1-A_0) V_0|| / (lambda_9(A_1) - delta), measured sin Theta(V_0, V_1).
(C) refresh = subspace iteration X <- orth(p_m(A_1) X), p_m Chebyshev of degree m = 36 normalised p(0) = 1, on
    [0.12, lambda_max] (fixed threshold, v1.1 Table 11) or on [lambda_9(A_1), lambda_max] (oracle gap-resolving filter);
    cold start = Gaussian random X, warm start = old exact ground space V_0.  Sweeps to tan Theta <= tau, and the exact
    two-grid factor of the 2-slot block-QR prolongator built from the stale / refreshed / exact subspace.
d_h = 4 throughout; A_1 is re-shifted so that lambda_min(A_1) = delta (shift does not change eigenvectors).
Run: OMP_NUM_THREADS=1 python3 -I t8_warmstart.py
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # write nothing next to the scripts or into cwd
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.linalg as sla
from t8_common import (SQ2, LAM1, K0_scalar, valley_vectors, block_sites, blockqr_P, twogrid_sparse,
                       cheb_filter, piflux_links_dh, K0_from_links, rho_TG_formula)

DH, DELTA = 4, 0.01
rng_master = np.random.default_rng(20261208)


def gap_formula(L):
    return 2 * SQ2 - 2 * np.sqrt(1 + np.cos(2 * np.pi / L) ** 2)


def lowest(A, k, sigma):
    w, V = spla.eigsh(A.tocsc(), k=k, sigma=sigma, which='LM', tol=1e-12)
    o = np.argsort(w)
    return w[o], V[:, o]


def ground_space_uniform(L):
    v1, v2 = valley_vectors(L)
    cols = []
    for v in (v1, v2):
        for a in range(DH):
            e = np.zeros(DH); e[a] = 1.0
            cols.append(np.kron(v, e))
    return np.array(cols).T                       # n x 8, orthonormal


def drift_links(L, eps, rng):
    Ux, Uy = piflux_links_dh(L, DH)
    out = []
    for U in (Ux, Uy):
        G = rng.standard_normal((L * L, DH, DH))
        X = (G - np.transpose(G, (0, 2, 1))) / 2
        X /= np.linalg.norm(X, 2, axis=(1, 2))[:, None, None]
        R = np.array([sla.expm(eps * Xi) for Xi in X]).reshape(L, L, DH, DH)
        out.append(np.einsum('xyab,xybc->xyac', U, R))
    return out


def sin_theta(V, W):
    s = np.linalg.svd(W.T @ V, compute_uv=False)
    return float(np.sqrt(max(0.0, 1 - s.min() ** 2)))


def tan_theta(X, W):
    """tan of the largest principal angle between span(X) (orthonormal) and span(W) (orthonormal)."""
    C = W.T @ X
    S = X - W @ C
    return float(np.linalg.norm(S @ np.linalg.inv(C), 2))


def orth(X):
    Q, _ = np.linalg.qr(X)
    return Q


def setup(L, eps, seed):
    rng = np.random.default_rng(seed)
    n = L * L * DH
    K00 = sp.kron(K0_scalar(L), sp.identity(DH), format='csr')
    A0 = (K00 + (DELTA - LAM1) * sp.identity(n)).tocsr()
    Ux, Uy = drift_links(L, eps, rng)
    K01 = K0_from_links(Ux, Uy)
    w, V = lowest(K01, 10, LAM1 - 0.2)
    lam1p = w[0]
    A1 = (K01 + (DELTA - lam1p) * sp.identity(n)).tocsr()
    lam = w - lam1p + DELTA                       # spectrum of A1 (lowest 10)
    V1 = V[:, :8]
    V0 = ground_space_uniform(L)
    E = (A1 - A0).tocsr()
    epsA = float(np.abs(spla.eigsh(E, k=1, which='LM', return_eigenvectors=False, tol=1e-8))[0])
    lmax = float(spla.eigsh(A1, k=1, which='LA', return_eigenvectors=False, tol=1e-8)[0])
    return dict(A0=A0, A1=A1, V0=V0, V1=V1, lam=lam, E=E, epsA=epsA, lmax=lmax, rng=rng,
                dUmax=2 * np.sin(eps / 2))


def refresh(A1, X0, W, lam_lo, lam_hi, m, taus, smax):
    X = orth(X0)
    t = tan_theta(X, W)
    hist = {tau: (0 if t <= tau else None) for tau in taus}
    s = 0
    while s < smax and any(v is None for v in hist.values()):
        X = orth(cheb_filter(A1, X, lam_lo, lam_hi, m))
        s += 1
        t = tan_theta(X, W)
        for tau in taus:
            if hist[tau] is None and t <= tau:
                hist[tau] = s
    return hist, X, t


print("=== (A) ground-cluster gap Delta_g(L) = lambda_9 - lambda_8 (d_h = 4: multiplicity 8 / next level) ===")
for L in [8, 12, 16, 32, 64, 128]:
    w, _ = lowest(K0_scalar(L), 10, LAM1 - 0.2)
    num = w[2] - w[1]                             # scalar: 2-fold ground level, then next level
    print(f"  L={L:4d}: Lanczos {num:.8f}  formula {gap_formula(L):.8f}  Delta_g*L^2 = {gap_formula(L)*L*L:7.4f}"
          f"  (limit 2 sqrt2 pi^2 = {2*SQ2*np.pi**2:.4f});  8*eps_U < Delta_g/2 needs eps_U < {gap_formula(L)/16:.2e}")

print("\n=== (B) Davis-Kahan check under random so(4) link drift (delta = 0.01) ===")
print("  columns: eps | eps_A=||A1-A0|| (observed <= 4||dU||; rigorous <= 8||dU||) | Delta_g | a-priori DK eps_A/(Delta_g-eps_A) | a-posteriori"
      " ||E V0||/(lam9(A1)-delta) | measured sin(Theta) | sin/(eps L) | lam9(A1)-lam8(A1)")
store = {}
for L in [12, 16, 32, 64]:
    for eps in [0.002, 0.01, 0.04]:
        t0 = time.time()
        S = setup(L, eps, seed=1000 * L + int(1e4 * eps))
        store[(L, eps)] = S
        g = gap_formula(L)
        pri = S['epsA'] / (g - S['epsA']) if S['epsA'] < g else float('nan')
        EV = np.linalg.norm(S['E'] @ S['V0'], 2)
        den = S['lam'][8] - DELTA
        post = EV / den if den > 0 else float('nan')
        st = sin_theta(S['V0'], S['V1'])
        pri_s = f"{pri:9.3e}" if np.isfinite(pri) else "  vacuous"
        post_s = f"{post:9.3e}" if (np.isfinite(post) and post < 1) else ("  vacuous" if not np.isfinite(post) else f"{post:9.3e}(>1)")
        print(f"  L={L:3d} eps={eps:5.3f}: eps_A={S['epsA']:.4f} (4||dU|| {4*S['dUmax']:.4f}, 8||dU|| {8*S['dUmax']:.4f}) | Delta_g={g:.5f} | DK {pri_s} |"
              f" post {post_s} | sin={st:.4f} | sin/(eps L)={st/(eps*L):.3f} | lam9-lam8={S['lam'][8]-S['lam'][7]:.5f}"
              f"  ({time.time()-t0:.1f}s)", flush=True)

print("\n=== (C) refresh cost (sweeps of a degree-36 Chebyshev filter + QR) and two-grid quality ===")
print("  rho_TG(ideal before drift) from the closed form; rho_TG(stale) = P built from V0 (no refresh); rho_TG(exact) = P from V1")
M_DEG, TAUS = 36, (1e-1, 1e-3)
for L in [16, 32, 64]:
    rI, _ = rho_TG_formula(L, DELTA)
    bs = block_sites(L)
    for eps in [0.002, 0.04]:
        t0 = time.time()
        S = store[(L, eps)]
        A1, V0, V1, lam, lmax = S['A1'], S['V0'], S['V1'], S['lam'], S['lmax'] * 1.001
        rs = twogrid_sparse(A1, blockqr_P(V0, bs, DH))
        re = twogrid_sparse(A1, blockqr_P(V1, bs, DH))
        Xc0 = S['rng'].standard_normal(V0.shape)
        line = (f"  L={L:3d} eps={eps:5.3f}: rho_TG ideal(before)={rI:.4f} stale={rs:.4f} exact(after)={re:.4f};"
                f" tan(V0,V1)={tan_theta(V0, V1):.3e}, tan(cold,V1)={tan_theta(orth(Xc0), V1):.2e}\n")
        for fname, lo in [("fixed lam_lo=0.12", 0.12), ("oracle lam_lo=lam9", lam[8])]:
            hc, Xc, tc = refresh(A1, Xc0, V1, lo, lmax, M_DEG, TAUS, 300)
            hw, Xw, tw = refresh(A1, V0, V1, lo, lmax, M_DEG, TAUS, 300)
            ratio = [(hc[t] / hw[t]) if (hc[t] and hw[t]) else (float('inf') if hc[t] and hw[t] == 0 else float('nan')) for t in TAUS]
            line += (f"      {fname:20s}: sweeps to tan<=1e-1 cold {hc[1e-1]} / warm {hw[1e-1]}  (ratio {ratio[0]:.2f});"
                     f"  to tan<=1e-3 cold {hc[1e-3]} / warm {hw[1e-3]}  (ratio {ratio[1]:.2f})\n")
        rw = twogrid_sparse(A1, blockqr_P(Xw, bs, DH))
        line += f"      after warm refresh (oracle filter, tan={tw:.1e}): rho_TG={rw:.4f}   ({time.time()-t0:.1f}s)"
        print(line, flush=True)

print("\n=== (D) filter rates of Theorem 8.14 (uniform pi-flux, no drift, d_h = 4, delta = 0.01; lam_max = delta + 4 sqrt2) ===")
print("  oracle filter on [lam_9, lam_max]: gamma <= 1/T_m(1+2 eta), eta = Delta_g/(lam_max - lam_9); m_min = degree with ln(1/gamma) >= 1;")
print("  fixed filter on [0.12, lam_max] (v1.1 Table 11): gamma_fixed = T_m(y_9)/T_m(y_8) (exact for lam_9 < 0.12) and its bound")
print("  exp(-2 m Delta_g / ((lam_max - 0.12) sqrt(y_9^2 - 1)))")
Tm = lambda m, y: np.cosh(m * np.arccosh(y))
for L in [16, 32, 64, 128, 256]:
    g = gap_formula(L); lmx = DELTA + 4 * SQ2; l8, l9 = DELTA, DELTA + g
    eta = g / (lmx - l9)
    gam_or = 1 / Tm(M_DEG, 1 + 2 * eta)
    m_min = int(np.ceil((1 + np.log(2)) / np.arccosh(1 + 2 * eta)))
    lo = 0.12
    if l9 < lo:
        y8 = (lmx + lo - 2 * l8) / (lmx - lo); y9 = (lmx + lo - 2 * l9) / (lmx - lo)
        gam_fx = Tm(M_DEG, y9) / Tm(M_DEG, y8)
        bnd = np.exp(-2 * M_DEG * g / ((lmx - lo) * np.sqrt(y9 ** 2 - 1)))
        fx = f"gamma_fixed(m=36) = {gam_fx:.4f} (>= bound {bnd:.4f}); sweeps per decade = {np.log(10)/np.log(1/gam_fx):6.1f}"
    else:
        fx = "lam_9 >= 0.12: fixed filter is gap-resolving"
    print(f"  L={L:4d}: Delta_g={g:.5f}, eta={eta:.2e}, oracle gamma(m=36) <= {gam_or:.3e} (sweeps/decade {np.log(10)/np.log(1/gam_or):.2f}),"
          f" m_min = {m_min} = {m_min/L:.3f} L | {fx}")
