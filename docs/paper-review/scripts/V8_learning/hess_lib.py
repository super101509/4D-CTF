"""
Library: second-variation (Hessian) of the 4D-CTF comp-sector energy at a flat
Higgs vacuum x* = (phi_i = r0 e0, U_e = I), in exponential coordinates, using the
Riemannian metric (6.2): sum |dphi|^2 + sum tr(Omega^T Omega).

Energy terms (paper eqs. 3.6-3.9, Thm 6.2 setting):
  E_pot  = sum_i lam/4 (|phi_i|^2-1)^2 + alpha/2 |phi_i|^2       (isotropic, A=alpha I)
  E_s    = c2/2 sum_e w_e |phi_i - U_e phi_j|^2
  E_YM   = sum_p beta_p (d - tr H_p)
  E_anc  = -mu/2 sum_e ln det(cU I + sym(U_e^T U_base))   (U_base = I)
  pins   = kappa/2 |phi_i - r0 e0|^2 on pinned vertices (soft), or hard Dirichlet

Quadratic form (Hessian) at x*:
  Q = sum_i 2 lam r0^2 (e0.dphi_i)^2 + sum_e c2 w_e |dphi_i - dphi_j - r0 Om_e e0|^2
      + sum_p beta_p |sum_{e in dp} s_e Om_e|_F^2 + lam_g sum_e |Om_e|_F^2 + pins
  with lam_g = mu/(2(cU+1)).
"""
import numpy as np
import itertools


def so_basis(d):
    """Orthonormal basis of so(d) wrt <A,B> = tr(A^T B)."""
    B = []
    idx = []
    for a in range(d):
        for b in range(a + 1, d):
            M = np.zeros((d, d))
            M[a, b] = 1.0 / np.sqrt(2)
            M[b, a] = -1.0 / np.sqrt(2)
            B.append(M)
            idx.append((a, b))
    return B, idx


def build_hessian(V, edges, plaquettes, d, lam=1.0, alpha=0.0, c2=1.0, w=None,
                  beta=None, mu=0.0, cU=1.1, pins_soft=None, kappa=1.0,
                  pins_hard=None):
    """Return dense Hessian matrix H (Q = x^T H x) at the flat vacuum.
    edges: list of (i,j) oriented edges (U_e = U_ij acts phi_j -> frame of i).
    plaquettes: list of lists of (edge_index, sign).
    """
    r0 = np.sqrt(1 - alpha / lam)
    e0 = np.zeros(d); e0[0] = 1.0
    B, _ = so_basis(d)
    nso = len(B)
    nE = len(edges)
    nphi = V * d
    n = nphi + nE * nso
    if w is None:
        w = np.ones(nE)
    H = np.zeros((n, n))

    def phi_idx(i):
        return np.arange(i * d, (i + 1) * d)

    def om_idx(e):
        return np.arange(nphi + e * nso, nphi + (e + 1) * nso)

    # Higgs radial term: 2 lam r0^2 (e0.dphi)^2
    for i in range(V):
        ii = phi_idx(i)
        H[np.ix_(ii, ii)] += 2 * lam * r0 ** 2 * np.outer(e0, e0)
    # Strain: c2 w |dphi_i - dphi_j - r0 Om e0|^2 ; linear map A_e: x -> R^d
    Be0 = np.array([Bk @ e0 for Bk in B]).T  # d x nso
    for e, (i, j) in enumerate(edges):
        A = np.zeros((d, n))
        A[:, phi_idx(i)] += np.eye(d)
        A[:, phi_idx(j)] -= np.eye(d)
        A[:, om_idx(e)] -= r0 * Be0
        H += c2 * w[e] * A.T @ A
    # YM: beta_p |sum s_e Om_e|^2 (componentwise in orthonormal basis)
    if beta is not None and len(plaquettes) > 0:
        for p, pl in enumerate(plaquettes):
            A = np.zeros((nso, n))
            for (e, s) in pl:
                A[:, om_idx(e)] += s * np.eye(nso)
            H += beta[p] * A.T @ A
    # anchor
    lam_g = mu / (2 * (cU + 1))
    for e in range(nE):
        oo = om_idx(e)
        H[oo, oo] += lam_g
    # soft pins
    if pins_soft is not None:
        for i in pins_soft:
            ii = phi_idx(i)
            H[np.ix_(ii, ii)] += kappa * np.eye(d)
    keep = np.ones(n, dtype=bool)
    if pins_hard is not None:
        for i in pins_hard:
            keep[phi_idx(i)] = False
    H = H[np.ix_(keep, keep)]
    return H, lam_g


def chain(V):
    return [(i, i + 1) for i in range(V - 1)]


def ring(V):
    return [(i, (i + 1) % V) for i in range(V)]


def grid_torus(L):
    """Periodic L x L grid; edges and square plaquettes."""
    vid = lambda x, y: (x % L) * L + (y % L)
    edges = []
    emap = {}
    for x in range(L):
        for y in range(L):
            for (dx, dy) in [(1, 0), (0, 1)]:
                a, b = vid(x, y), vid(x + dx, y + dy)
                emap[(a, b)] = len(edges)
                edges.append((a, b))
    plaq = []
    for x in range(L):
        for y in range(L):
            v0, v1, v2, v3 = vid(x, y), vid(x + 1, y), vid(x + 1, y + 1), vid(x, y + 1)
            cyc = [v0, v1, v2, v3, v0]
            pl = []
            for a, b in zip(cyc[:-1], cyc[1:]):
                if (a, b) in emap:
                    pl.append((emap[(a, b)], +1))
                else:
                    pl.append((emap[(b, a)], -1))
            plaq.append(pl)
    return L * L, edges, plaq


def grid_open(X, Y):
    vid = lambda x, y: x * Y + y
    edges = []
    emap = {}
    for x in range(X):
        for y in range(Y):
            for (dx, dy) in [(1, 0), (0, 1)]:
                if x + dx < X and y + dy < Y:
                    a, b = vid(x, y), vid(x + dx, y + dy)
                    emap[(a, b)] = len(edges)
                    edges.append((a, b))
    plaq = []
    for x in range(X - 1):
        for y in range(Y - 1):
            v0, v1, v2, v3 = vid(x, y), vid(x + 1, y), vid(x + 1, y + 1), vid(x, y + 1)
            cyc = [v0, v1, v2, v3, v0]
            pl = []
            for a, b in zip(cyc[:-1], cyc[1:]):
                if (a, b) in emap:
                    pl.append((emap[(a, b)], +1))
                else:
                    pl.append((emap[(b, a)], -1))
            plaq.append(pl)
    return X * Y, edges, plaq


def pyramid(X0, Y0, Z=None):
    """b_rg = 2 pyramid complex of Definition 3.1 (p. 8-9).
    Returns V, edges (with layer & type), plaquettes (list of (edge, sign)),
    vertex layer array."""
    import math
    if Z is None:
        Z = int(math.ceil(math.log2(max(X0, Y0)))) + 1
    Xs = [int(math.ceil(X0 / 2 ** z)) for z in range(Z)]
    Ys = [int(math.ceil(Y0 / 2 ** z)) for z in range(Z)]
    vid = {}
    layer = []
    for z in range(Z):
        for x in range(Xs[z]):
            for y in range(Ys[z]):
                vid[(x, y, z)] = len(layer)
                layer.append(z)
    edges, etype, elayer = [], [], []
    emap = {}

    def add_edge(a, b, t, zl):
        emap[(a, b)] = len(edges)
        edges.append((a, b)); etype.append(t); elayer.append(zl)

    for z in range(Z):
        for x in range(Xs[z]):
            for y in range(Ys[z]):
                for (dx, dy) in [(1, 0), (0, 1)]:
                    if x + dx < Xs[z] and y + dy < Ys[z]:
                        add_edge(vid[(x, y, z)], vid[(x + dx, y + dy, z)], 'h', z)

    def children(X, Y, z):  # children in layer z of parent (X,Y,z+1)
        ch = []
        for a in (0, 1):
            for b in (0, 1):
                c = (2 * X + a, 2 * Y + b, z)
                if c in vid:
                    ch.append(c)
        return ch

    for z in range(Z - 1):
        for X in range(Xs[z + 1]):
            for Y in range(Ys[z + 1]):
                P = vid[(X, Y, z + 1)]
                for c in children(X, Y, z):
                    add_edge(vid[c], P, 'v', z)  # child -> parent edge, layer z

    def eref(a, b):
        if (a, b) in emap:
            return (emap[(a, b)], +1)
        return (emap[(b, a)], -1)

    def cyc_plaq(cyc):
        cyc = list(cyc) + [cyc[0]]
        return [eref(a, b) for a, b in zip(cyc[:-1], cyc[1:])]

    plaq, ptype, players = [], [], []
    # horizontal squares
    for z in range(Z):
        for x in range(Xs[z] - 1):
            for y in range(Ys[z] - 1):
                cyc = [vid[(x, y, z)], vid[(x + 1, y, z)], vid[(x + 1, y + 1, z)], vid[(x, y + 1, z)]]
                plaq.append(cyc_plaq(cyc)); ptype.append('sq'); players.append(z)
    # triangles P -> c1 -> c2 -> P for horizontally adjacent children of same parent
    for z in range(Z - 1):
        for X in range(Xs[z + 1]):
            for Y in range(Ys[z + 1]):
                P = vid[(X, Y, z + 1)]
                ch = children(X, Y, z)
                for c1, c2 in itertools.combinations(ch, 2):
                    if abs(c1[0] - c2[0]) + abs(c1[1] - c2[1]) == 1:
                        plaq.append(cyc_plaq([P, vid[c1], vid[c2]])); ptype.append('tri'); players.append(z)
    # trapezoids P -> c -> c' -> P' -> P for horizontally adjacent parents, adjacent boundary children
    for z in range(Z - 1):
        for X in range(Xs[z + 1]):
            for Y in range(Ys[z + 1]):
                for (dX, dY) in [(1, 0), (0, 1)]:
                    if (X + dX, Y + dY, z + 1) not in vid:
                        continue
                    P = vid[(X, Y, z + 1)]; Pp = vid[(X + dX, Y + dY, z + 1)]
                    for c in children(X, Y, z):
                        for cp in children(X + dX, Y + dY, z):
                            if abs(c[0] - cp[0]) + abs(c[1] - cp[1]) == 1:
                                plaq.append(cyc_plaq([P, vid[c], vid[cp], Pp])); ptype.append('trap'); players.append(z)
    return len(layer), edges, etype, elayer, plaq, ptype, players, np.array(layer), Z


def betti1(V, edges, plaq):
    """b1 of the 2-complex over R (assumes connected 1-skeleton)."""
    nE = len(edges)
    D2 = np.zeros((nE, len(plaq)))
    for p, pl in enumerate(plaq):
        for (e, s) in pl:
            D2[e, p] += s
    D1 = np.zeros((V, nE))
    for e, (a, b) in enumerate(edges):
        D1[a, e] -= 1; D1[b, e] += 1
    r1 = np.linalg.matrix_rank(D1)
    r2 = np.linalg.matrix_rank(D2) if len(plaq) else 0
    # check d1 d2 = 0
    if len(plaq):
        assert np.allclose(D1 @ D2, 0)
    return nE - r1 - r2
