"""Chapter 8, Section 8.6: v2.0 §6 'on a flat bundle, volume-matched RG gives lambda_2 = Theta(1/log^2 L)'.

Operator (Definition 8.15): b_rg = 2 pyramid over an L x L base (L = 2^(Z-1)), levels z = 0..Z-1 (apex 1 x 1).
Horizontal nearest-neighbour edges on level z with weight 4^z w0 (free or periodic base); vertical child->parent edges
with weight eta 4^z w0 per child at level z (v2.0 §3.1 item 3: w_perp(z_P)/4 per child, w_perp(z) = eta 4^z w0);
vertex masses m(z) = 4^z tau0^2 e^{2 alpha_tau z} (v2.0 §2.2).  A pure-gauge (flat, trivial-holonomy) bundle of fibre
dimension d is unitarily equivalent to d copies of this scalar problem.  lambda_2 := smallest non-zero eigenvalue of
K u = lambda M u (mass-weighted metric).  Checks:
 (A) alpha_tau = 0: Theorem 8.16 bounds  2 eta w0/(tau0^2 Z (Z-1)) <= lambda_2 <= 2 (eta w0/tau0^2)(1 - cos(pi/Z));
     free and periodic base; eta in {0.25, 0.5, 1, 2}; depth fraction of the Fiedler vector; lambda_max (Gershgorin).
 (B) alpha_tau != 0: Theorem 8.16 (ii)-(iii).  General lower bound lambda_2 >= (eta w0/tau0^2)/S,
     S = sum_{k=1}^{Z-1} k e^{2 alpha (Z-1-k)};  alpha > 0 upper bound (apex test function)
     (eta w0/tau0^2) q (e^{2 alpha} - q)/(1 - q), q = e^{-2 alpha (Z-1)} = L^{-2 alpha/ln 2};
     alpha < 0 upper bound (half-split test function) (eta w0/tau0^2)/(Z-1) + c_b (w0/tau0^2)/(Z-1)^2, c_b = 24 (free), 48 (periodic);
     the depth-mode (reduced weighted path) eigenvalue is an exact eigenvalue and hence also an upper bound.
 (C) unweighted metric M = I (Remark 8.17) = the case alpha_tau = -ln 2, tau0 = 1: cross-check and lambda_max(K) = Theta(L^2).
Run: OMP_NUM_THREADS=1 python3 -I t8_pyramid_fiedler.py
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # write nothing next to the scripts or into cwd
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from t8_common import pyramid


def low_gen(K, Mdiag, k=3, sigma=-1e-4):
    d = 1 / np.sqrt(Mdiag)
    B = (sp.diags(d) @ K @ sp.diags(d)).tocsc()
    w, Y = spla.eigsh(B, k=k, sigma=sigma, which='LM', tol=1e-12)
    o = np.argsort(w)
    return w[o], (d[:, None] * Y[:, o])


def lam_max_gen(K, Mdiag):
    d = 1 / np.sqrt(Mdiag)
    B = (sp.diags(d) @ K @ sp.diags(d)).tocsr()
    return float(spla.eigsh(B, k=1, which='LA', return_eigenvectors=False, tol=1e-9)[0])


def depth_fraction(u, Mdiag, lev):
    """Fraction of ||u||_M^2 carried by the level-wise (mass-weighted) means, i.e. by the depth-mode subspace."""
    tot = np.sum(Mdiag * u * u)
    dep = 0.0
    for z in np.unique(lev):
        s = lev == z
        mb = np.sum(Mdiag[s] * u[s]) / np.sum(Mdiag[s])
        dep += np.sum(Mdiag[s]) * mb * mb
    return dep / tot


def trial_quotient(K, Mdiag, L, lev, periodic):
    """Rayleigh quotient of f = (1 - z/(Z-1)) cos(pi xi/L) (free) or cos(2 pi xi/L) (periodic) at block centres xi."""
    Z = int(round(np.log2(L))) + 1
    f = np.zeros(K.shape[0]); off = 0
    for z in range(Z):
        Lz = L >> z
        X = np.repeat(np.arange(Lz), Lz)
        xi = (2 ** z) * (X + 0.5)
        c = np.cos((2 if periodic else 1) * np.pi * xi / L)
        f[off:off + Lz * Lz] = (1 - z / (Z - 1)) * c if z < Z - 1 else 0.0
        off += Lz * Lz
    if abs(np.sum(Mdiag * f)) > 1e-9 * np.sum(Mdiag * np.abs(f)):
        raise RuntimeError("trial function not M-orthogonal to constants")
    return float(f @ (K @ f)) / float(np.sum(Mdiag * f * f))


W0, TAU0 = 1.0, 1.0
print("=== (A) mass-matched metric, alpha_tau = 0: Theorem 8.16 ===")
print("  columns: L Z | lambda_2 | lower 2eta/(Z(Z-1)) | depth-mode upper 2eta(1-cos(pi/Z)) | lambda_2 Z^2 | "
      "ratio lambda_2/lower, upper/lambda_2 | depth fraction of Fiedler vector | lambda_max (Gershgorin bound 2(4+2eta))")
worst_lo, worst_up = np.inf, np.inf
for eta, Ls, bases in [(0.5, [8, 16, 32, 64, 128, 256], (False, True)), (1.0, [8, 16, 32, 64, 128, 256], (False, True)),
                       (0.25, [8, 16, 32, 64, 128], (False,)), (2.0, [8, 16, 32, 64, 128], (False,))]:
    for periodic in bases:
        print(f"  -- eta = {eta}, {'periodic' if periodic else 'free'} base --")
        for L in Ls:
            t0 = time.time()
            Z = int(round(np.log2(L))) + 1
            K, Md, lev = pyramid(L, W0, eta, TAU0, periodic=periodic)
            w, V = low_gen(K, Md)
            lam2 = w[1]
            lo = 2 * eta * W0 / (TAU0 ** 2 * Z * (Z - 1))
            up = 2 * eta * W0 / TAU0 ** 2 * (1 - np.cos(np.pi / Z))
            worst_lo = min(worst_lo, lam2 / lo); worst_up = min(worst_up, up / lam2)
            lmx = lam_max_gen(K, Md) if L <= 128 else float('nan')
            print(f"  L={L:4d} Z={Z:2d} | {lam2:.10f} | {lo:.6f} | {up:.10f} | {lam2*Z*Z:7.4f} | {lam2/lo:6.3f}, {up/lam2:6.3f} |"
                  f" depth {depth_fraction(V[:, 1], Md, lev):.4f} | lam_max {('%.4f' % lmx) if L <= 128 else 'skipped(L>128)'} (<= {2*(4+2*eta)*W0/TAU0**2:.1f})"
                  f"  (|lambda_1|={abs(w[0]):.1e}, {time.time()-t0:.1f}s)", flush=True)
print(f"  minimum over all runs: lambda_2/lower = {worst_lo:.4f} (>= 1 required), upper/lambda_2 = {worst_up:.4f} (>= 1 required)")
print(f"  eta pi^2/4 = {0.5*np.pi**2/4:.4f} (eta = 0.5), {np.pi**2/4:.4f} (eta = 1): conjectured limit of lambda_2 Z^2 (free base)")



def reduced_path_lam2(Z, alpha):
    """Depth modes: K f = lam M f restricted to level-constant vectors = weighted path, unit edges, masses e^{2 alpha z}."""
    Kp = np.zeros((Z, Z))
    for z in range(Z - 1):
        Kp[z, z] += 1; Kp[z + 1, z + 1] += 1; Kp[z, z + 1] -= 1; Kp[z + 1, z] -= 1
    mu = np.exp(2 * alpha * np.arange(Z))
    d = 1 / np.sqrt(mu)
    return np.sort(np.linalg.eigvalsh(d[:, None] * Kp * d[None, :]))[1]


def halfsplit_quotient(K, Mdiag, L, lev, periodic):
    """Rayleigh quotient of u = s(x) (1 - z/(Z-1)), s = +1 on the left half of the base, -1 on the right half."""
    Z = int(round(np.log2(L))) + 1
    u = np.zeros(K.shape[0]); off = 0
    for z in range(Z):
        Lz = L >> z
        X = np.repeat(np.arange(Lz), Lz)
        u[off:off + Lz * Lz] = (np.where(X < Lz // 2, 1.0, -1.0) * (1 - z / (Z - 1))) if z < Z - 1 else 0.0
        off += Lz * Lz
    assert abs(np.sum(Mdiag * u)) < 1e-9 * np.sum(Mdiag * np.abs(u))
    return float(u @ (K @ u)) / float(np.sum(Mdiag * u * u))


ETA = 0.5
print("\n=== (B) alpha_tau != 0, eta = 0.5, w0 = tau0 = 1: Theorem 8.16 (ii)-(iii) ===")
for alpha, periodic in [(0.1, False), (0.25, False), (0.5, False), (-0.25, False), (-np.log(2), False), (-0.25, True)]:
    rows = []
    print(f"  -- alpha_tau = {alpha:+.4f}, {'periodic' if periodic else 'free'} base --")
    for L in [8, 16, 32, 64, 128, 256]:
        Z = int(round(np.log2(L))) + 1
        K, Md, lev = pyramid(L, W0, ETA, TAU0, periodic=periodic, alpha_tau=alpha)
        w, V = low_gen(K, Md, sigma=-1e-9)
        lam2 = w[1]
        S = sum(k * np.exp(2 * alpha * (Z - 1 - k)) for k in range(1, Z))
        lo = ETA * W0 / (TAU0 ** 2 * S)
        dp = ETA * W0 / TAU0 ** 2 * reduced_path_lam2(Z, alpha)
        if alpha > 0:
            q = np.exp(-2 * alpha * (Z - 1))
            up = ETA * W0 / TAU0 ** 2 * q * (np.exp(2 * alpha) - q) / (1 - q)
            scal = f"lambda_2 L^(2a/ln2) = {lam2 * L ** (2 * alpha / np.log(2)):.4f}"
        else:
            up = ETA * W0 / (TAU0 ** 2 * (Z - 1)) + (48 if periodic else 24) * W0 / (TAU0 ** 2 * (Z - 1) ** 2)
            scal = f"lambda_2 (Z-1) = {lam2 * (Z - 1):.4f}, half-split quotient {halfsplit_quotient(K, Md, L, lev, periodic):.5f}"
        ok = lo <= lam2 * (1 + 1e-9) and lam2 <= min(up, dp) * (1 + 1e-9)
        rows.append((L, lam2))
        print(f"  L={L:4d} Z={Z}: lambda_2 = {lam2:.5e} | lower (eta/S) {lo:.5e} | analytic upper {up:.5e} | depth-mode {dp:.5e} | ok={ok}"
              f" | depth fraction {depth_fraction(V[:, 1], Md, lev):.3f} | {scal}", flush=True)
    r = np.array(rows)
    sl = np.polyfit(np.log(r[-3:, 0]), np.log(r[-3:, 1]), 1)[0]
    pred = (f"-2 alpha/ln 2 = {-2*alpha/np.log(2):.3f}" if alpha > 0 else "Theta(1/log L): asymptotic slope 0, local slope -1/ln L")
    print(f"  local log-log slope (L = 64..256) = {sl:.3f}; prediction {pred}")

print("\n=== (C) unweighted metric M = I (mass_matched=False, same weights), eta = 0.5 ===")
for periodic in (False, True):
    for L in [8, 32, 128, 256]:
        Z = int(round(np.log2(L))) + 1
        K, Md, lev = pyramid(L, W0, ETA, TAU0, periodic=periodic, mass_matched=False)
        w, _ = low_gen(K, Md)
        K2, Md2, _ = pyramid(L, W0, ETA, 1.0, periodic=periodic, alpha_tau=-np.log(2))
        w2, _ = low_gen(K2, Md2)
        lmx = lam_max_gen(K, Md)
        print(f"  {'periodic' if periodic else 'free    '} L={L:4d}: lambda_2(K) = {w[1]:.6f} (alpha=-ln2 run: {w2[1]:.6f}, |M - I| = "
              f"{np.abs(Md2 - 1).max():.1e}); lower 3 eta/(4(Z-1)) = {3*ETA/(4*(Z-1)):.6f}; lambda_max(K) = {lmx:.1f} = {lmx/L**2:.4f} L^2;"
              f" condition number lambda_max/lambda_2 = {lmx/w[1]:.3e}", flush=True)
