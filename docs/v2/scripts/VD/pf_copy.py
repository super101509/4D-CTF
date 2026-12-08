# Verbatim copy of docs/paper-review/scripts/V5_multigrid_speedups/pf.py (copied so that importing it writes no bytecode into the repo).
"""Common builders for uniform / scrambled pi-flux covariant Laplacian (d_h = 4).
Convention: (K0 phi)_i = sum_{j~i} (phi_i - U_ij phi_j), U_ji = U_ij^T.
Landau gauge: U_{(x,y)->(x+1,y)} = I, U_{(x,y)->(x,y+1)} = (-1)^x I.
Covariantly constant transport i->j: phi_j = U_ji phi_i.
"""
import numpy as np
import scipy.sparse as sp
from scipy.stats import special_ortho_group

MU = 0.01
OMEGA = 0.14
LAM1 = 4 - 2 * np.sqrt(2)


def idx(x, y, L):
    return (x % L) * L + (y % L)


def links(L, dh=4, gauge=None):
    """Return dict of U_ij (i->j neighbour, j = i + e) for e in {x,y}: U[(i,j)] = dh x dh."""
    U = {}
    I = np.eye(dh)
    for x in range(L):
        for y in range(L):
            i = idx(x, y, L)
            jx = idx(x + 1, y, L)
            jy = idx(x, y + 1, L)
            Ux = I.copy()
            Uy = ((-1) ** x) * I
            if gauge is not None:
                Ux = gauge[i] @ Ux @ gauge[jx].T
                Uy = gauge[i] @ Uy @ gauge[jy].T
            # U_ij used in (K phi)_i = ... - U_ij phi_j ; set U_{i,jx}=Ux, U_{jx,i}=Ux^T
            U[(i, jx)] = Ux
            U[(jx, i)] = Ux.T
            U[(i, jy)] = Uy
            U[(jy, i)] = Uy.T
    return U


def build_K0(L, dh=4, gauge=None):
    U = links(L, dh, gauge)
    n = L * L * dh
    rows, cols, vals = [], [], []
    for x in range(L):
        for y in range(L):
            i = idx(x, y, L)
            for a in range(dh):
                rows.append(i * dh + a); cols.append(i * dh + a); vals.append(4.0)
            for (dx, dy) in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
                j = idx(x + dx, y + dy, L)
                M = U[(i, j)]
                for a in range(dh):
                    for b in range(dh):
                        if M[a, b] != 0:
                            rows.append(i * dh + a); cols.append(j * dh + b); vals.append(-M[a, b])
    K = sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
    K.sum_duplicates()
    return K, U


def random_gauge(L, dh=4, seed=0):
    rng = np.random.default_rng(seed)
    return [special_ortho_group.rvs(dh, random_state=rng) for _ in range(L * L)]


def blocks(L):
    """2x2 blocks: list of (corner, [sites in order (0,0),(1,0),(0,1),(1,1)])"""
    out = []
    for X in range(L // 2):
        for Y in range(L // 2):
            cs = [idx(2 * X + dx, 2 * Y + dy, L) for (dx, dy) in [(0, 0), (1, 0), (0, 1), (1, 1)]]
            out.append(cs)
    return out


def static_P(L, U, dh=4, covariant=True, diag_path='x_then_y'):
    """Static block-spin averaging prolongator, block rank dh, orthonormal columns.
    covariant=True: T_c = parallel transport from block corner along a tree path.
    covariant=False: plain averaging (identity transports) in the given gauge."""
    n = L * L * dh
    nb = (L // 2) ** 2
    rows, cols, vals = [], [], []
    I = np.eye(dh)
    for b, cs in enumerate(blocks(L)):
        c00, c10, c01, c11 = cs
        if covariant:
            T = {c00: I,
                 c10: U[(c10, c00)],
                 c01: U[(c01, c00)]}
            if diag_path == 'x_then_y':
                T[c11] = U[(c11, c10)] @ U[(c10, c00)]
            else:
                T[c11] = U[(c11, c01)] @ U[(c01, c00)]
        else:
            T = {c: I for c in cs}
        for c in cs:
            Tc = 0.5 * T[c]
            for a in range(dh):
                for k in range(dh):
                    if Tc[a, k] != 0:
                        rows.append(c * dh + a); cols.append(b * dh + k); vals.append(Tc[a, k])
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, nb * dh))


def adaptive_P(L, V, dh=4):
    """Block-QR prolongator from test vectors V (n x Nv): per 2x2 block, orthonormal basis of the
    restriction (block rank = Nv)."""
    n, Nv = V.shape
    nb = (L // 2) ** 2
    rows, cols, vals = [], [], []
    for b, cs in enumerate(blocks(L)):
        ind = np.concatenate([np.arange(c * dh, c * dh + dh) for c in cs])
        Q, R = np.linalg.qr(V[ind, :])
        for r_local, r in enumerate(ind):
            for k in range(Nv):
                rows.append(r); cols.append(b * Nv + k); vals.append(Q[r_local, k])
    return sp.csr_matrix((vals, (rows, cols)), shape=(n, nb * Nv))
