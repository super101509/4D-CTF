import os
"""G34: global lambda_min of Hess E(x*) under Remedy R1 (spectral log-det anchor)
plus pinning, versus system size.

Part A: full Hessian (d=3) on a 1D chain with one pinned vertex (reader's test).
Part B: check the block decomposition: tangential block (scalar u on vertices,
        scalar omega on edges) is d-independent and carries lambda_min.
Part C: the paper's own b_rg=2 pyramid (Def. 3.1) with volume-matched weights
        (6.29) / (3.20), comp YM beta(z)=4^z beta0, anchor lam_g, and
        (i) one pinned z=0 vertex, (ii) all z=0 vertices pinned (sensory surface),
        (iii) no pin (Neumann).
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hess_lib import build_hessian, chain, pyramid

mu, cU = 2.4, 1.1
lam_g = mu / (2 * (cU + 1))
print('per-edge anchor curvature lam_gauge = mu/(2(cU+1)) =', lam_g)

# ---------------- Part A: chain, full Hessian, d = 3 ----------------
print('\nPart A: chain, d=3, lam=1, alpha=0 (r0=1), c2 w=1, mu=2.4, cU=1.1')
for pin in ('hard', 'soft k=1'):
    out = []
    Vs = [2, 4, 8, 16, 32, 64]
    for V in Vs:
        E = chain(V)
        if pin == 'hard':
            H, _ = build_hessian(V, E, [], 3, mu=mu, cU=cU, pins_hard=[0])
        else:
            H, _ = build_hessian(V, E, [], 3, mu=mu, cU=cU, pins_soft=[0], kappa=1.0)
        ev = np.linalg.eigvalsh(H)
        out.append(ev[0])
    sl = np.polyfit(np.log(Vs[2:]), np.log(out[2:]), 1)[0]
    print(f'  pin={pin:9s}: lam_min(V) =', ' '.join(f'{x:.4g}' for x in out), f'| slope(log-log, V>=8) = {sl:.2f}')

# without pin: exact zero modes = d-1
H, _ = build_hessian(8, chain(8), [], 3, mu=mu, cU=cU)
ev = np.linalg.eigvalsh(H)
print('  no pin, V=8: number of zero eigenvalues =', int(np.sum(np.abs(ev) < 1e-10)), '(expected d-1 = 2)')


# ---------------- Part B/C: scalar tangential block ----------------
def tangential_block(V, edges, plaq, w_e, beta_p, lam_g, r0=1.0, c2=1.0, pin_soft=None, kappa=1.0,
                     pin_hard=None):
    """Sparse tangential block for one broken direction b:
    Q = sum_e c2 w_e (u_i - u_j + r0 om_e/sqrt2)^2 + sum_p beta_p (sum s om)^2 + lam_g sum om^2 + pins.
    (Exactly the e_b / B_{0b} block of the full Hessian.)"""
    nE = len(edges)
    rows, cols, vals = [], [], []
    # strain rows
    A_rows, A_cols, A_vals = [], [], []
    for e, (i, j) in enumerate(edges):
        A_rows += [e, e, e]; A_cols += [i, j, V + e]; A_vals += [1.0, -1.0, r0 / np.sqrt(2)]
    A = sp.csr_matrix((A_vals, (A_rows, A_cols)), shape=(nE, V + nE))
    H = A.T @ sp.diags(c2 * np.asarray(w_e)) @ A
    if plaq is not None and len(plaq):
        C_rows, C_cols, C_vals = [], [], []
        for p, pl in enumerate(plaq):
            for (e, s) in pl:
                C_rows.append(p); C_cols.append(V + e); C_vals.append(float(s))
        C = sp.csr_matrix((C_vals, (C_rows, C_cols)), shape=(len(plaq), V + nE))
        H = H + C.T @ sp.diags(np.asarray(beta_p)) @ C
    diag = np.zeros(V + nE)
    diag[V:] += lam_g
    if pin_soft is not None:
        diag[np.asarray(pin_soft)] += kappa
    H = (H + sp.diags(diag)).tocsr()
    if pin_hard is not None:
        keep = np.ones(V + nE, bool); keep[np.asarray(pin_hard)] = False
        H = H[keep][:, keep]
    return H


# Part B: compare block with full Hessian on a small pyramid
V, E, et, el, P, pt, pl, layer, Z = pyramid(4, 4)
w_e = np.array([4.0 ** el[e] * (1.0 if et[e] == 'h' else 1.0) for e in range(len(E))])
beta_p = np.array([4.0 ** pl[p] for p in range(len(P))])
pins = list(np.where(layer == 0)[0])
Hfull, _ = build_hessian(V, E, P, 3, mu=mu, cU=cU, w=w_e, beta=beta_p, pins_soft=pins, kappa=1.0)
Hb = tangential_block(V, E, P, w_e, beta_p, lam_g, pin_soft=pins, kappa=1.0).toarray()
evf = np.linalg.eigvalsh(Hfull)[0]
evb = np.linalg.eigvalsh(Hb)[0]
print(f'\nPart B: pyramid L=4, full d=3 Hessian lam_min = {evf:.10f}; tangential block lam_min = {evb:.10f}')
Hfull4, _ = build_hessian(V, E, P, 4, mu=mu, cU=cU, w=w_e, beta=beta_p, pins_soft=pins, kappa=1.0)
print(f'        same with d=4: full lam_min = {np.linalg.eigvalsh(Hfull4)[0]:.10f}')


def lam_min_sparse(H):
    n = H.shape[0]
    if n < 2500:
        return np.linalg.eigvalsh(H.toarray())[0]
    vals = spla.eigsh(H, k=1, sigma=-1e-3, which='LM', return_eigenvectors=False)
    return float(np.min(vals))


# Part C: pyramid scaling
print('\nPart C: b_rg=2 pyramid (Def 3.1), tangential block, r0=1, c2=1, mu=2.4, cU=1.1')
print('  weights: volume-matched w(z)=4^z (horiz & vert), beta(z)=4^z (comp YM); or unit weights')
for wscheme in ('4^z', 'unit'):
    for pinmode in ('one z=0 vertex (soft k=1)', 'all z=0 vertices (soft k=1)', 'all z=0 vertices (soft k=0.05)'):
        res = []
        Ls = [4, 8, 16, 32, 64]
        for L in Ls:
            V, E, et, el, P, pt, pl, layer, Z = pyramid(L, L)
            if wscheme == '4^z':
                w_e = 4.0 ** np.array(el, float)
                beta_p = 4.0 ** np.array(pl, float)
            else:
                w_e = np.ones(len(E)); beta_p = np.ones(len(P))
            if pinmode.startswith('one'):
                pins = [int(np.where(layer == 0)[0][0])]; k = 1.0
            else:
                pins = list(np.where(layer == 0)[0]); k = 1.0 if 'k=1)' in pinmode else 0.05
            H = tangential_block(V, E, P, w_e, beta_p, lam_g, pin_soft=pins, kappa=k)
            res.append(lam_min_sparse(H))
        print(f'  w={wscheme:4s} pin={pinmode:32s}: L=' + ' '.join(str(L) for L in Ls) + ' -> lam_min = ' +
              ' '.join(f'{x:.3e}' for x in res))
