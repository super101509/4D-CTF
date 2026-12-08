"""Chapter 8, Section 8.6 (Proposition 8.18): does the hybrid scaling-edge + collective Haar-wavelet RG cell
(v2.0 §3.1 item 3, comp/sig form) preserve lambda_2 = Theta(1/log^2 L) of the volume-matched pyramid (alpha_tau = 0)?

Slot-0 pyramid (Definition 8.15, t8_common.pyramid): K0, M0 (vertical per-child weight w_perp(z_P)/4 = eta 4^{z_c} w0).
Slot-1 variables y_P, one per parent P (levels z_P >= 1), mass mu_P = s_mu 4^{z_P} tau0^2, cell energy
   a_P || y_P - (B x)_P ||^2,   (B x)_P = (1/4) sum_{c in ch(P)} eps_c x_c,   a_P = w_perp(z_P) = eta 4^{z_P} w0,
eps in {stripe (+,-,+,-) in (x,y)-lexicographic child order, checkerboard}; optional horizontal slot-1 edges of weight
4^{z_P} w0 between same-level parents.  Full stiffness  K = [[K0 + B^T A B, -B^T A], [-A B, A + K1h]],  M = diag(M0, M1).
Checks: (i) K (1, 0) = 0 and lambda_2 > 0 (flat field has zero energy, no new null modes);
(ii) the depth mode (x level-constant, y = 0) is an exact eigenvector with eigenvalue 2 eta (1 - cos(pi/Z)) (upper bound);
(iii) lower bound lambda_2 >= min( l0 / (1 + 2 rho l0), 1/(2 nu) ), l0 = lambda_2(K0, M0),
     rho = max_P mu_P / (4 w_c(P)), nu = max_P mu_P / a_P   (proof in Proposition 8.18);
(iv) lambda_max stays O(1) (Gershgorin).
Run: OMP_NUM_THREADS=1 python3 -I t8_pyramid_hybrid.py
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # write nothing next to the scripts or into cwd
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from t8_common import pyramid

W0, TAU0, ETA = 1.0, 1.0, 0.5


def slot1_blocks(L, eps_kind, s_mu, horiz):
    Z = int(round(np.log2(L))) + 1
    offs0 = []; n0 = 0
    for z in range(Z):
        offs0.append(n0); n0 += (L >> z) ** 2
    offs1 = {}; n1 = 0
    for z in range(1, Z):
        offs1[z] = n1; n1 += (L >> z) ** 2
    rows, cols, vals = [], [], []
    a = np.zeros(n1); mu = np.zeros(n1); wc = np.zeros(n1)
    hI, hJ, hW = [], [], []
    for zP in range(1, Z):
        LP = L >> zP; Lc = L >> (zP - 1)
        X, Y = np.meshgrid(np.arange(LP), np.arange(LP), indexing='ij'); X = X.ravel(); Y = Y.ravel()
        pid = offs1[zP] + X * LP + Y
        a[pid] = ETA * 4.0 ** zP * W0
        mu[pid] = s_mu * 4.0 ** zP * TAU0 ** 2
        wc[pid] = ETA * 4.0 ** (zP - 1) * W0
        for (dx, dy) in [(0, 0), (0, 1), (1, 0), (1, 1)]:
            if eps_kind == 'stripe':
                e = 1.0 if dy == 0 else -1.0          # (+,-,+,-) in (0,0),(0,1),(1,0),(1,1) order
            else:
                e = 1.0 if (dx + dy) % 2 == 0 else -1.0
            cid = offs0[zP - 1] + (2 * X + dx) * Lc + (2 * Y + dy)
            rows.append(pid); cols.append(cid); vals.append(np.full(pid.size, e / 4.0))
        if horiz and LP > 1:
            for (dx, dy) in [(1, 0), (0, 1)]:
                m = (X + dx < LP) & (Y + dy < LP)
                hI.append(pid[m]); hJ.append(offs1[zP] + (X[m] + dx) * LP + (Y[m] + dy)); hW.append(np.full(m.sum(), 4.0 ** zP * W0))
    B = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n1, n0))
    if hI:
        I = np.concatenate(hI); J = np.concatenate(hJ); Wt = np.concatenate(hW)
        K1h = sp.csr_matrix((np.concatenate([Wt, Wt, -Wt, -Wt]), (np.concatenate([I, J, I, J]), np.concatenate([I, J, J, I]))), shape=(n1, n1))
    else:
        K1h = sp.csr_matrix((n1, n1))
    return B, a, mu, wc, K1h


def gen_low(K, Md, k=3):
    d = 1 / np.sqrt(Md)
    Bm = (sp.diags(d) @ K @ sp.diags(d)).tocsc()
    w, Y = spla.eigsh(Bm, k=k, sigma=-1e-4, which='LM', tol=1e-12)
    o = np.argsort(w)
    return w[o], d[:, None] * Y[:, o]


def gen_max(K, Md):
    d = 1 / np.sqrt(Md)
    Bm = (sp.diags(d) @ K @ sp.diags(d)).tocsr()
    return float(spla.eigsh(Bm, k=1, which='LA', return_eigenvectors=False, tol=1e-8, maxiter=20000)[0])


print("eta = %.2f, w0 = tau0 = 1, alpha_tau = 0, free base; slot-1 weight a_P = w_perp(z_P) = eta 4^z_P, per-child slot-0 weight w_perp/4" % ETA)
print("columns: L Z | l0 = lambda_2(slot-0 pyramid) | lambda_1, lambda_2 (augmented) | lower bound | depth-mode upper (exact eig., residual) |"
      " lambda_2 Z^2 | ratio lambda_2/l0 | lambda_max (Gershgorin)")
worst = np.inf
for eps_kind, s_mu, horiz, Ls in [('stripe', 1.0, False, [8, 16, 32, 64, 128, 256]), ('checker', 1.0, False, [8, 16, 32, 64, 128]),
                                  ('stripe', 1.0, True, [8, 16, 32, 64, 128]), ('stripe', 8.0, False, [8, 16, 32, 64, 128]),
                                  ('stripe', 8.0, True, [8, 16, 32, 64, 128])]:
    print(f"\n-- eps = {eps_kind}, slot-1 mass = {s_mu:g} x 4^z tau0^2, horizontal slot-1 edges: {horiz} --")
    for L in Ls:
        t0 = time.time()
        Z = int(round(np.log2(L))) + 1
        K0, M0, lev = pyramid(L, W0, ETA, TAU0, periodic=False)
        l0 = gen_low(K0, M0, k=2)[0][1]
        B, a, mu, wc, K1h = slot1_blocks(L, eps_kind, s_mu, horiz)
        A = sp.diags(a)
        K = sp.bmat([[K0 + B.T @ A @ B, -B.T @ A], [-A @ B, A + K1h]]).tocsr()
        Md = np.concatenate([M0, mu])
        n0 = K0.shape[0]
        one = np.concatenate([np.ones(n0), np.zeros(B.shape[0])])
        r_flat = np.abs(K @ one).max()
        w, V = gen_low(K, Md, k=3)
        rho = np.max(mu / (4 * wc)); nu = np.max(mu / a)
        lower = min(l0 / (1 + 2 * rho * l0), 1 / (2 * nu))
        lam_d = 2 * ETA * W0 / TAU0 ** 2 * (1 - np.cos(np.pi / Z))
        # depth mode: level-constant x = cos(pi (z + 1/2)/Z), y = 0
        xd = np.cos(np.pi * (lev + 0.5) / Z)
        ud = np.concatenate([xd, np.zeros(B.shape[0])])
        res = np.linalg.norm(K @ ud - lam_d * Md * ud) / np.linalg.norm(Md * ud)
        worst = min(worst, w[1] / lower)
        lmx = gen_max(K, Md) if L <= 64 else float('nan')
        rows_K = np.abs(K).sum(axis=1).A1 / Md
        print(f"  L={L:4d} Z={Z:2d} | l0={l0:.6f} | lam1={w[0]:+.1e} lam2={w[1]:.6f} | lower {lower:.6f} | upper {lam_d:.6f} (res {res:.1e}) |"
              f" {w[1]*Z*Z:6.3f} | {w[1]/l0:.4f} | lam_max {('%.3f' % lmx) if L <= 64 else 'skipped'} (<= {rows_K.max():.2f}) |"
              f" |K 1| = {r_flat:.1e}  ({time.time()-t0:.1f}s)", flush=True)
print(f"\nminimum over all runs of lambda_2 / lower bound = {worst:.4f} (>= 1 required)")
print("mem sector (scheme 5A): phi_P^(1),mem is slaved, y = B x exactly (no mass, no energy) -> lambda_2 = l0 identically.")
