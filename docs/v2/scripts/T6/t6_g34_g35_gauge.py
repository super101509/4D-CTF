"""T6 / G34, G35: Hessian of the comp energy at a flat Higgs vacuum (U = I, phi_i = r0 e0).

Quadratic form (metric (6.2)):
  Q = sum_i 2 lam r0^2 (e0.dphi_i)^2 + sum_e c2 w_e |dphi_i - dphi_j - r0 Om_e e0|^2
      + sum_p beta_p |sum_{e in dp} s_e Om_e|_F^2 + lam_g sum_e |Om_e|_F^2 + kappa sum_{i in S} |dphi_i|^2
Checks:
 A. exact block decomposition: radial + (d-1) identical tangential blocks + so(d-1) block (>= lam_g)
 B. dim ker (mu_U = 0) = (6.5) + b1 * C(d-1,2) on chains, rings, open grids, tori, periodic pyramids
 C. Dirichlet (test-vector) upper bound lam_min <= lam_g mu1/(r0^2/2 + mu1); chain ~ V^-2, pyramid ~ 1/V
 D. size-uniform lower bound for the full quadtree pyramid with all z=0 sites pinned:
        lam_min >= min(kappa/2, c2 w_perp_min/2, lam_g/(1+r0^2))
 E. torus: H_p = I on every plaquette does not imply pure gauge (non-trivial cycle holonomy)
Reuses the verified review library hess_lib.py (copied alongside).
"""
import os
import sys
import itertools
from math import comb
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hess_lib import build_hessian, chain, ring, grid_torus, grid_open, pyramid, betti1, so_basis

mu, cU = 2.4, 1.1
lam_g = mu / (2 * (cU + 1))


def nullity(H, tol=1e-8):
    ev = np.linalg.eigvalsh(H)
    return int(np.sum(np.abs(ev) < tol * max(1.0, np.abs(ev).max()))), ev


def formula65(V, d):
    return V * comb(d, 2) - comb(d - 1, 2)


def periodic_pyramid(L, cap=False):
    """Layers L, L/2, ..., down to the first odd/<=3 size; every layer periodic; v1.1 Def 3.1 cells
    (squares, parent-child triangles, trapezoids incl. wrap-around). cap=True adds an apex coning off the top layer."""
    sizes = [L]
    while sizes[-1] % 2 == 0 and sizes[-1] > 3:
        sizes.append(sizes[-1] // 2)
    vid = {}
    for z, n in enumerate(sizes):
        for x in range(n):
            for y in range(n):
                vid[(x, y, z)] = len(vid)
    edges, emap = [], {}

    def add(a, b):
        if (a, b) in emap or (b, a) in emap:
            return
        emap[(a, b)] = len(edges); edges.append((a, b))

    for z, n in enumerate(sizes):
        for x in range(n):
            for y in range(n):
                add(vid[(x, y, z)], vid[((x + 1) % n, y, z)])
                add(vid[(x, y, z)], vid[(x, (y + 1) % n, z)])
    for z in range(len(sizes) - 1):
        n = sizes[z]
        for x in range(n):
            for y in range(n):
                add(vid[(x, y, z)], vid[(x // 2, y // 2, z + 1)])

    def eref(a, b):
        return (emap[(a, b)], +1) if (a, b) in emap else (emap[(b, a)], -1)

    def cyc(c):
        c = list(c) + [c[0]]
        return [eref(a, b) for a, b in zip(c[:-1], c[1:])]

    plaq = []
    for z, n in enumerate(sizes):
        for x in range(n):
            for y in range(n):
                plaq.append(cyc([vid[(x, y, z)], vid[((x + 1) % n, y, z)], vid[((x + 1) % n, (y + 1) % n, z)], vid[(x, (y + 1) % n, z)]]))
    for z in range(len(sizes) - 1):
        n, N = sizes[z], sizes[z + 1]
        for X in range(N):
            for Y in range(N):
                P = vid[(X, Y, z + 1)]
                ch = [(2 * X + a, 2 * Y + b) for a in (0, 1) for b in (0, 1)]
                for c1, c2 in itertools.combinations(ch, 2):
                    if abs(c1[0] - c2[0]) + abs(c1[1] - c2[1]) == 1:
                        plaq.append(cyc([P, vid[(c1[0], c1[1], z)], vid[(c2[0], c2[1], z)]]))
                for (dX, dY) in ((1, 0), (0, 1)):
                    Pp = vid[((X + dX) % N, (Y + dY) % N, z + 1)]
                    for b in (0, 1):
                        if dX:
                            c, cp = (2 * X + 1, 2 * Y + b), ((2 * X + 2) % n, 2 * Y + b)
                        else:
                            c, cp = (2 * X + b, 2 * Y + 1), (2 * X + b, (2 * Y + 2) % n)
                        plaq.append(cyc([P, vid[(c[0], c[1], z)], vid[(cp[0], cp[1], z)], Pp]))
    if cap:
        A = len(vid); vid[('apex',)] = A
        top = len(sizes) - 1
        tops = [vid[(x, y, top)] for x in range(sizes[-1]) for y in range(sizes[-1])]
        for t in tops:
            add(t, A)
        for e in list(edges):
            a, b = e
            if a in tops and b in tops:
                plaq.append(cyc([a, b, A]))
    return len(vid), edges, plaq, sizes


# ------------------------------------------------------------------ A. block decomposition
print("=== A. block decomposition at the flat vacuum (pyramid L=4, all z=0 soft-pinned, d=4)")
V, E, et, el, P, pt, pl, layer, Z = pyramid(4, 4)
w_e = 4.0 ** np.array(el, float); beta_p = 4.0 ** np.array(pl, float)
pins = list(np.where(layer == 0)[0])
lam, r0, c2, kap = 1.0, 1.0, 1.0, 1.0
d = 4
Hfull, _ = build_hessian(V, E, P, d, lam=lam, c2=c2, w=w_e, beta=beta_p, mu=mu, cU=cU, pins_soft=pins, kappa=kap)
evf = np.linalg.eigvalsh(Hfull)
nE, nP = len(E), len(P)
# radial block (u^r on vertices): 2 lam r0^2 u^2 + c2 w (u_i - u_j)^2 + pins
D1 = np.zeros((nE, V))
for e, (i, j) in enumerate(E):
    D1[e, i] += 1; D1[e, j] -= 1
pin_diag = np.zeros(V); pin_diag[pins] = kap
Hrad = 2 * lam * r0 ** 2 * np.eye(V) + c2 * D1.T @ np.diag(w_e) @ D1 + np.diag(pin_diag)
# tangential block (u^b on vertices, omega^b on edges): c2 w (u_i - u_j - r0 om/sqrt2)^2 + beta (sum s om)^2 + lam_g om^2 + pins
A_t = np.hstack([D1, -r0 / np.sqrt(2) * np.eye(nE)])
D2 = np.zeros((nP, nE))
for p, plq in enumerate(P):
    for (e, s) in plq:
        D2[p, e] += s
B_t = np.hstack([np.zeros((nP, V)), D2])
Htan = c2 * A_t.T @ np.diag(w_e) @ A_t + B_t.T @ np.diag(beta_p) @ B_t + np.diag(np.r_[pin_diag, lam_g * np.ones(nE)])
# so(d-1) block (Omega^perp on edges): beta (sum s Om)^2 + lam_g Om^2
Hperp = D2.T @ np.diag(beta_p) @ D2 + lam_g * np.eye(nE)
blocks = np.sort(np.r_[np.linalg.eigvalsh(Hrad), np.tile(np.linalg.eigvalsh(Htan), d - 1), np.tile(np.linalg.eigvalsh(Hperp), comb(d - 1, 2))])
print("  full Hessian dim %d ; union of blocks dim %d ; max |sorted eigenvalue difference| = %.2e" % (
    len(evf), len(blocks), np.max(np.abs(np.sort(evf) - blocks))))
print("  lam_min: full %.10f | radial %.6f | tangential %.10f | so(d-1) %.10f (lam_g = %.10f)" % (
    evf[0], np.linalg.eigvalsh(Hrad)[0], np.linalg.eigvalsh(Htan)[0], np.linalg.eigvalsh(Hperp)[0], lam_g))

# ------------------------------------------------------------------ B. kernel dimension with b1
print("\n=== B. dim ker Hess (mu_U = 0, beta > 0 on all listed plaquettes) vs (6.5) + b1*C(d-1,2)")
cases = []
cases.append(("chain V=6 (tree)", 6, chain(6), []))
cases.append(("4-ring unfilled (b1=1)", 4, ring(4), []))
cases.append(("4-ring filled", 4, ring(4), [[(0, 1), (1, 1), (2, 1), (3, 1)]]))
Vg, Eg, Pg = grid_open(3, 3); cases.append(("open 3x3 grid filled", Vg, Eg, Pg))
Vt, Et, Pt = grid_torus(3); cases.append(("periodic 3x3 torus filled", Vt, Et, Pt))
Vt4, Et4, Pt4 = grid_torus(4); cases.append(("periodic 4x4 torus filled", Vt4, Et4, Pt4))
Vp, Ep, Pp, sz = periodic_pyramid(6); cases.append(("periodic pyramid %s" % sz, Vp, Ep, Pp))
Vc, Ec, Pc, szc = periodic_pyramid(6, cap=True); cases.append(("periodic pyramid %s + apex cone" % szc, Vc, Ec, Pc))
print("  %-40s d   V  |E|  |P|  b1  nullity  (6.5)+b1*C(d-1,2)" % "complex")
for (name, V_, E_, P_) in cases:
    b1 = betti1(V_, E_, P_)
    for d_ in (3, 4):
        beta_ = np.ones(len(P_)) if len(P_) else None
        H, _ = build_hessian(V_, E_, P_, d_, lam=1.0, alpha=0.0, c2=1.0, beta=beta_, mu=0.0)
        nl, _ = nullity(H)
        print("  %-40s %d  %3d  %3d  %3d  %2d  %6d   %6d" % (name, d_, V_, len(E_), len(P_), b1, nl, formula65(V_, d_) + b1 * comb(d_ - 1, 2)))
# with the anchor the extra moduli are lifted exactly to lam_g
H, _ = build_hessian(Vt4, Et4, Pt4, 4, lam=1.0, c2=1.0, beta=np.ones(len(Pt4)), mu=mu, cU=cU)
ev = np.linalg.eigvalsh(H)
print("  4x4 torus, d=4, mu_U=2.4: #zero eigenvalues = %d (expected d-1 = 3 global rotations), smallest nonzero = %.6f, "
      "#eigenvalues equal to lam_g (+-1e-9) = %d" % (int(np.sum(np.abs(ev) < 1e-9)), ev[np.abs(ev) > 1e-9][0], int(np.sum(np.abs(ev - lam_g) < 1e-9))))
for L in (12, 24):
    V_, E_, P_, s_ = periodic_pyramid(L)
    Vc_, Ec_, Pc_, _ = periodic_pyramid(L, cap=True)
    print("  periodic pyramid L=%d layers %s: b1 = %d ; with apex cone: b1 = %d" % (L, s_, betti1(V_, E_, P_), betti1(Vc_, Ec_, Pc_)))
for L in (4, 8, 16):
    V_, E_, et_, el_, P_, pt_, pl_, lay_, Z_ = pyramid(L, L)
    print("  open pyramid (v1.1 Def 3.1) L=%d: b1 = %d" % (L, betti1(V_, E_, P_)))

# ------------------------------------------------------------------ C. Dirichlet upper bound
print("\n=== C. test-vector upper bound  lam_min <= lam_g*mu1/(r0^2/2 + mu1), mu1 = Dirichlet eigenvalue of the graph Laplacian")
print("  chain, d=3, one end hard-pinned (mu1 = 2-2cos(pi/(2V-1)))")
for V_ in (2, 4, 8, 16, 32, 64):
    H, _ = build_hessian(V_, chain(V_), [], 3, mu=mu, cU=cU, pins_hard=[0])
    lmin = np.linalg.eigvalsh(H)[0]
    mu1 = 2 - 2 * np.cos(np.pi / (2 * V_ - 1))
    ub = lam_g * mu1 / (r0 ** 2 / 2 + mu1)
    print("    V=%3d: lam_min = %.6e  <=  bound %.6e   (ratio %.3f)  V^2*lam_min = %.4f" % (V_, lmin, ub, lmin / ub, V_ ** 2 * lmin))


def tangential_block_sparse(V_, E_, P_, w_, beta_, lam_g_, kap_, pins_soft_, r0_=1.0, c2_=1.0):
    nE_ = len(E_)
    rows, cols, vals = [], [], []
    for e, (i, j) in enumerate(E_):
        rows += [e, e, e]; cols += [i, j, V_ + e]; vals += [1.0, -1.0, -r0_ / np.sqrt(2)]
    A = sp.csr_matrix((vals, (rows, cols)), shape=(nE_, V_ + nE_))
    H = A.T @ sp.diags(c2_ * np.asarray(w_)) @ A
    if len(P_):
        rr, cc, vv = [], [], []
        for p, plq in enumerate(P_):
            for (e, s) in plq:
                rr.append(p); cc.append(V_ + e); vv.append(float(s))
        C = sp.csr_matrix((vv, (rr, cc)), shape=(len(P_), V_ + nE_))
        H = H + C.T @ sp.diags(np.asarray(beta_)) @ C
    dg = np.zeros(V_ + nE_); dg[V_:] = lam_g_
    dg[np.asarray(pins_soft_, int)] += kap_
    return (H + sp.diags(dg)).tocsc()


def smallest(Hs):
    n = Hs.shape[0]
    if n <= 3000:
        return np.linalg.eigvalsh(Hs.toarray())[0]
    return float(spla.eigsh(Hs, k=1, sigma=-1e-4, which="LM", return_eigenvectors=False)[0])


print("  b_rg=2 pyramid (v1.1 Def 3.1, w=beta=4^z), one z=0 site soft-pinned (kappa=1): tangential block lam_min vs bounds")
for L in (4, 8, 16, 32, 64):
    V_, E_, et_, el_, P_, pt_, pl_, lay_, Z_ = pyramid(L, L)
    w_ = 4.0 ** np.array(el_, float); b_ = 4.0 ** np.array(pl_, float)
    pin = [int(np.where(lay_ == 0)[0][0])]
    lmin = smallest(tangential_block_sparse(V_, E_, P_, w_, b_, lam_g, 1.0, pin))
    # unweighted graph Laplacian, Dirichlet at the pin
    nE_ = len(E_)
    D = sp.csr_matrix((np.r_[np.ones(nE_), -np.ones(nE_)], (np.r_[np.arange(nE_), np.arange(nE_)], np.r_[[i for i, j in E_], [j for i, j in E_]])), shape=(nE_, V_))
    Lg = (D.T @ D).tocsr()
    keep = np.ones(V_, bool); keep[pin] = False
    Ld = Lg[keep][:, keep].tocsc()
    mu1 = smallest(Ld)
    deg = Lg.diagonal()[pin[0]]
    a_const = deg / (V_ - 1)
    print("    L=%3d V=%6d: lam_min = %.3e <= Dirichlet bound %.3e <= constant-test bound %.3e ;  V*lam_min = %.3f" % (
        L, V_, lmin, lam_g * mu1 / (0.5 + mu1), lam_g * a_const / (0.5 + a_const), V_ * lmin))

# ------------------------------------------------------------------ D. size-uniform lower bound
print("\n=== D. full quadtree pyramid, all z=0 sites soft-pinned: lam_min vs  min(kappa/2, c2 w_perp_min/2, lam_g/(1+r0^2))")
for kap_ in (1.0, 0.05):
    bound = min(kap_ / 2, 1.0 / 2, lam_g / (1 + r0 ** 2))
    out = []
    for L in (4, 8, 16, 32, 64):
        V_, E_, et_, el_, P_, pt_, pl_, lay_, Z_ = pyramid(L, L)
        w_ = 4.0 ** np.array(el_, float); b_ = 4.0 ** np.array(pl_, float)
        pins_ = list(np.where(lay_ == 0)[0])
        lt = smallest(tangential_block_sparse(V_, E_, P_, w_, b_, lam_g, kap_, pins_))
        # radial block lower bound: >= 2 lam r0^2 = 2 ; so(d-1) block >= lam_g ; so lam_min = min(lt, ...)
        out.append(min(lt, lam_g, 2 * lam * r0 ** 2))
    print("  kappa=%.2f: bound %.4f ; lam_min(L=4..64) = %s" % (kap_, bound, " ".join("%.4f" % x for x in out)))
# also unit vertical weights (no volume matching) and anchor-weight variation
out = []
for L in (4, 8, 16, 32, 64):
    V_, E_, et_, el_, P_, pt_, pl_, lay_, Z_ = pyramid(L, L)
    pins_ = list(np.where(lay_ == 0)[0])
    lt = smallest(tangential_block_sparse(V_, E_, P_, np.ones(len(E_)), np.ones(len(P_)), lam_g, 1.0, pins_))
    out.append(min(lt, lam_g, 2.0))
print("  unit weights w=beta=1, kappa=1: bound %.4f ; lam_min = %s" % (min(0.5, 0.5, lam_g / 2), " ".join("%.4f" % x for x in out)))
# adversarial: random positive weights (w_e in [w_min, 5], beta in [0, 5], kappa_i in [kappa, 3]) on L=8
worst = np.inf
rng = np.random.default_rng(7)
V_, E_, et_, el_, P_, pt_, pl_, lay_, Z_ = pyramid(8, 8)
pins_ = list(np.where(lay_ == 0)[0])
for trial in range(200):
    w_ = rng.uniform(1.0, 5.0, len(E_)); b_ = rng.uniform(0.0, 5.0, len(P_))
    lgv = rng.uniform(lam_g, 3.0)
    lt = smallest(tangential_block_sparse(V_, E_, P_, w_, b_, lgv, 1.0, pins_))
    bnd = min(0.5, 0.5, lgv / 2)
    worst = min(worst, lt / bnd)
print("  200 random weightings (L=8, w_perp>=1, kappa=1, lam_g'>=lam_g): min lam_min/bound = %.4f (>= 1 required)" % worst)

# ------------------------------------------------------------------ E. torus: flat but not pure gauge
print("\n=== E. 4x4 torus: connection with all plaquette holonomies = I but non-trivial x-cycle holonomy")
L = 4
Vt, Et, Pt = grid_torus(L)
th = 0.7
R = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1.0]])
U = []
for (a, b) in Et:
    xa, ya = divmod(a, L); xb, yb = divmod(b, L)
    U.append(R if (xa == L - 1 and xb == 0) else np.eye(3))  # seam on the x-wrap edges
maxdev = 0.0
for plq in Pt:
    Hp = np.eye(3)
    for (e, s) in plq:
        Hp = Hp @ (U[e] if s > 0 else U[e].T)
    maxdev = max(maxdev, np.linalg.norm(Hp - np.eye(3)))
loop = np.eye(3)
for x in range(L):
    a, b = x * L + 0, ((x + 1) % L) * L + 0
    e = Et.index((a, b))
    loop = loop @ U[e]
print("  max_p |H_p - I| = %.2e ; |holonomy(x-cycle) - I| = %.4f  (pure gauge would give 0)" % (maxdev, np.linalg.norm(loop - np.eye(3))))
