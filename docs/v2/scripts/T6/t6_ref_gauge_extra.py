"""T6 referee checks for section 6.2 (G34, G35).

 A. b1 of the beta>0 plaquette complex under several readings of v2.0 section 2.1:
    periodic pyramids that run up to a single apex (L = 2^p, the reading of V_Omega = sum_{z=0}^{Z} N/4^z),
    truncated periodic pyramids, and complexes whose only 2-cells are the horizontal squares.
 B. v1.1 Thm 6.2 R2 when b1 > 0: a gauge-invariant loss has a non-zero gradient on the harmonic
    kernel directions for d = 3 (it uses the epsilon tensor), while for d >= 4 the gradient of every
    gauge-invariant loss is orthogonal to them (stabiliser SO(d-1) has no invariant vector in so(d-1)).
 C. adversarial test of the size-uniform lower bound of Thm 6.8(b) (tangential block, all z=0 pinned):
       lam_tan >= min{kappa/2, c2 w_perp_min/2, lam_g/(1+r0^2)}
    over per-edge / per-plaquette / per-site weights and r0 != 1 (random search + Nelder-Mead).
Run: OMP_NUM_THREADS=1 python3 -I t6_ref_gauge_extra.py   (prints only, writes nothing)
"""
import os
import sys
import numpy as np
from math import comb
from scipy.optimize import minimize
from scipy.linalg import expm

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hess_lib import build_hessian, ring, betti1, pyramid, so_basis

rng = np.random.default_rng(2026)


# ---------------------------------------------------------------- A. Betti numbers
def periodic_pyramid_multi(sizes, apex=False, squares_only=False):
    """Layers with the given side lengths (each layer periodic, parent of (x,y) is (x//2,y//2)).
    Edges are keyed by (layer, x, y, direction), so a side-2 periodic layer keeps its two distinct
    edges between neighbours (a genuine torus cell structure).  Cells as in v1.1 Def 3.1:
    squares, parent-child triangles (one per sibling edge), trapezoids (one per cross-parent edge).
    apex=True adds one vertex above the top layer, coning off its 1-skeleton (one triangle per edge)."""
    vid = {}
    for z, n in enumerate(sizes):
        for x in range(n):
            for y in range(n):
                vid[(z, x, y)] = len(vid)
    edges, ekey = [], {}

    def add(key, a, b):
        ekey[key] = len(edges)
        edges.append((a, b))

    for z, n in enumerate(sizes):
        for x in range(n):
            for y in range(n):
                add((z, x, y, 'x'), vid[(z, x, y)], vid[(z, (x + 1) % n, y)])
                add((z, x, y, 'y'), vid[(z, x, y)], vid[(z, x, (y + 1) % n)])
    for z in range(len(sizes) - 1):
        n = sizes[z]
        for x in range(n):
            for y in range(n):
                add((z, x, y, 'v'), vid[(z, x, y)], vid[(z + 1, x // 2, y // 2)])
    plaq = []
    for z, n in enumerate(sizes):
        for x in range(n):
            for y in range(n):
                plaq.append([(ekey[(z, x, y, 'x')], 1), (ekey[(z, (x + 1) % n, y, 'y')], 1),
                             (ekey[(z, x, (y + 1) % n, 'x')], -1), (ekey[(z, x, y, 'y')], -1)])
    if not squares_only:
        for z in range(len(sizes) - 1):
            n, N = sizes[z], sizes[z + 1]
            for x in range(n):
                for y in range(n):
                    for dirn, (dx, dy) in (('x', (1, 0)), ('y', (0, 1))):
                        x2, y2 = (x + dx) % n, (y + dy) % n
                        e_child = ekey[(z, x, y, dirn)]
                        P, P2 = (x // 2, y // 2), (x2 // 2, y2 // 2)
                        va, vb = ekey[(z, x, y, 'v')], ekey[(z, x2, y2, 'v')]
                        if P == P2:      # sibling edge -> triangle  c -> c2 -> P -> c
                            plaq.append([(e_child, 1), (vb, 1), (va, -1)])
                        else:            # cross-parent edge -> trapezoid c -> c2 -> P2 -> P -> c
                            # parent edge from P in the same direction (P2 = P + dir mod N)
                            e_par = ekey[(z + 1, P[0], P[1], dirn)]
                            assert vid[(z + 1, (P[0] + dx) % N, (P[1] + dy) % N)] == vid[(z + 1,) + P2]
                            plaq.append([(e_child, 1), (vb, 1), (e_par, -1), (va, -1)])
    V = len(vid)
    if apex:
        A = V
        V += 1
        top = len(sizes) - 1
        n = sizes[top]
        ap = {}
        for x in range(n):
            for y in range(n):
                ap[(x, y)] = len(edges)
                edges.append((vid[(top, x, y)], A))
        if not squares_only:
            for x in range(n):
                for y in range(n):
                    for dirn, (dx, dy) in (('x', (1, 0)), ('y', (0, 1))):
                        x2, y2 = (x + dx) % n, (y + dy) % n
                        plaq.append([(ekey[(top, x, y, dirn)], 1), (ap[(x2, y2)], 1), (ap[(x, y)], -1)])
    return V, edges, plaq


print("=== A. first Betti number b1 of the plaquette complex")
for sizes in ([8, 4, 2], [16, 8, 4, 2], [12, 6, 3], [6, 3]):
    for apex in (False, True):
        V, E, P = periodic_pyramid_multi(sizes, apex=apex)
        print("  periodic layers %-14s apex=%-5s (Def 3.1 cells, side-2 layer as a true torus): V=%4d |E|=%4d |P|=%4d  b1 = %d" % (
            sizes, apex, V, len(E), len(P), betti1(V, E, P)))
for sizes in ([8, 4, 2], [16, 8, 4, 2]):
    V, E, P = periodic_pyramid_multi(sizes, apex=True, squares_only=True)
    print("  periodic layers %-14s + apex, ONLY horizontal squares as 2-cells: V=%4d b1 = %d  (= (V-1) + #torus layers = %d)" % (
        sizes, V, betti1(V, E, P), V - 1 + len(sizes)))
for L in (4, 8, 16):
    V, E, et, el, P, pt, pl, lay, Z = pyramid(L, L)
    Psq = [p for p, t in zip(P, pt) if t == 'sq']
    print("  open pyramid L=%2d (v1.1 Def 3.1): all cells b1 = %d ; only horizontal squares b1 = %d (V - #layers = %d)" % (
        L, betti1(V, E, P), betti1(V, E, Psq), V - Z))
V, E, P = periodic_pyramid_multi([8], apex=False)
print("  single periodic 8x8 layer (the sig '2D torus mesh' of D.1): b1 = %d" % betti1(V, E, P))

# ---------------------------------------------------------------- B. R2 with b1 > 0
print("\n=== B. v1.1 Thm 6.2 R2 on the unfilled 4-ring (b1 = 1), mu_U = 0, flat vacuum phi = r0 e0, U = I")


def vee3(S):
    return np.array([S[2, 1], S[0, 2], S[1, 0]])


def ring_state(d, r0=1.0):
    phis = [r0 * np.eye(d)[0] for _ in range(4)]
    Us = [np.eye(d) for _ in range(4)]
    return phis, Us


def holonomy(Us):
    H = np.eye(Us[0].shape[0])
    for U in Us:            # edges (0,1),(1,2),(2,3),(3,0): based at vertex 0
        H = H @ U
    return H


def apply_gauge(phis, Us, gs):
    edges = ring(4)
    return [g @ p for g, p in zip(gs, phis)], [gs[i] @ U @ gs[j].T for (i, j), U in zip(edges, Us)]


def rand_so(d):
    Q, R = np.linalg.qr(rng.standard_normal((d, d)))
    Q = Q * np.sign(np.diag(R))
    if np.linalg.det(Q) < 0:
        Q[:, 0] = -Q[:, 0]
    return Q


def loss_vee(phis, Us):                        # d = 3 only: phi_0 . vee(skew H_gamma(0))
    H = holonomy(Us)
    return phis[0] @ vee3(0.5 * (H - H.T))


def make_invariant_losses(d):
    """gauge-invariant losses built from transported inner products, holonomy traces and,
    for d = 4, an epsilon-tensor (Pfaffian-type) contraction with two transported matter vectors."""
    W = rng.standard_normal(6)

    def L1(phis, Us):
        H = holonomy(Us)
        t01 = phis[0] @ Us[0] @ phis[1]
        t03 = phis[0] @ Us[3].T @ phis[3]
        return (W[0] * np.trace(H) + W[1] * np.trace(H @ H) + W[2] * phis[0] @ H @ phis[0]
                + W[3] * t01 ** 2 + W[4] * np.sin(t03) + W[5] * (phis[0] @ H @ H.T @ phis[0]))
    out = [("traces/transported products", L1)]
    if d == 4:
        eps = np.zeros((4, 4, 4, 4))
        import itertools
        for perm in itertools.permutations(range(4)):
            sgn = np.linalg.det(np.eye(4)[list(perm)])
            eps[perm] = sgn

        def L2(phis, Us):
            H = holonomy(Us)
            S = 0.5 * (H - H.T)
            a = phis[0]
            b = Us[0] @ phis[1]                 # phi_1 transported to vertex 0
            return np.einsum('abcd,ab,c,d->', eps, S, a, b) + np.einsum('abcd,ab,cd->', eps, S, S)
        out.append(("epsilon-tensor contractions", L2))
    return out


def tangent_basis(d, r0=1.0):
    """orthonormal-coordinate tangent vectors: phi blocks (4 x d) then Omega blocks (4 x so(d))."""
    B, idx = so_basis(d)
    return B, idx


def directional_derivative(loss, d, dphi, dOm, h=1e-6):
    phis, Us = ring_state(d)

    def at(t):
        p = [ph + t * dp for ph, dp in zip(phis, dphi)]
        U = [Ui @ expm(t * Om) for Ui, Om in zip(Us, dOm)]
        return loss(p, U)
    return (at(h) - at(-h)) / (2 * h)


for d in (3, 4):
    B, idx = so_basis(d)
    # harmonic directions: Omega_e = A for all four edges (constant cochain around the cycle), A in so(d-1) (A e0 = 0)
    stab = [Bk for Bk, (a, b) in zip(B, idx) if a >= 1]
    losses = make_invariant_losses(d)
    if d == 3:
        losses = [("phi_0 . vee(skew H_gamma(0))", loss_vee)] + losses
    for name, Lf in losses:
        # gauge invariance check
        phis, Us = ring_state(d)
        phis = [p + 0.3 * rng.standard_normal(d) for p in phis]
        Us = [expm(0.4 * sum(rng.standard_normal() * Bk for Bk in B)) for _ in range(4)]
        gs = [rand_so(d) for _ in range(4)]
        p2, U2 = apply_gauge(phis, Us, gs)
        inv_err = abs(Lf(p2, U2) - Lf(phis, Us))
        # derivative along harmonic so(d-1) directions and along pure-gauge directions
        harm = max(abs(directional_derivative(Lf, d, [np.zeros(d)] * 4, [A / 2.0] * 4)) for A in stab)
        gauge = 0.0
        for trial in range(5):
            xis = [sum(rng.standard_normal() * Bk for Bk in B) for _ in range(4)]
            dphi = [xi @ np.eye(d)[0] for xi in xis]
            dOm = [xis[i] - xis[j] for (i, j) in ring(4)]
            gauge = max(gauge, abs(directional_derivative(Lf, d, dphi, dOm)))
        print("  d=%d %-32s: |L(g.x) - L(x)| = %.1e ; max |dL| along pure-gauge directions = %.1e ; "
              "max |dL| along harmonic so(d-1) kernel directions = %.3e" % (d, name, inv_err, gauge, harm))
    # confirm that the harmonic directions are in ker Hess (mu_U = 0, no plaquettes on the ring)
    H, _ = build_hessian(4, ring(4), [], d, mu=0.0)
    nso = len(B)
    for A in stab:
        coeff = np.array([np.trace(Bk.T @ (A / 2.0)) for Bk in B])
        v = np.r_[np.zeros(4 * d), np.tile(coeff, 4)]
        print("  d=%d harmonic direction: |Hess v| = %.1e (in the kernel); nullity = %d = (6.5) + b1*C(d-1,2) = %d" % (
            d, np.linalg.norm(H @ v), int(np.sum(np.abs(np.linalg.eigvalsh(H)) < 1e-9)), 4 * comb(d, 2) - comb(d - 1, 2) + comb(d - 1, 2)))
        break

# ---------------------------------------------------------------- C. adversarial lower bound
print("\n=== C. adversarial search against Thm 6.8(b): lam_tan / min{kappa/2, c2 w_perp_min/2, lam_g/(1+r0^2)} >= 1")


def tangential_block(V, E, et, P, layer, w, beta, lamg_e, kap_i, r0):
    nE = len(E)
    n = V + nE
    H = np.zeros((n, n))
    for e, (i, j) in enumerate(E):
        a = np.zeros(n); a[i] = 1; a[j] = -1; a[V + e] = -r0 / np.sqrt(2)
        H += w[e] * np.outer(a, a)
    for p, plq in enumerate(P):
        a = np.zeros(n)
        for (e, s) in plq:
            a[V + e] += s
        H += beta[p] * np.outer(a, a)
    H[np.arange(V), np.arange(V)] += kap_i
    H[V + np.arange(nE), V + np.arange(nE)] += lamg_e
    return H


worst = (np.inf, None)
for L in (2, 4):
    V, E, et, el, P, pt, pl, layer, Z = pyramid(L, L)
    vert = np.array([t == 'v' for t in et])
    base = (layer == 0)
    nE, nP = len(E), len(P)

    def ratio(par, full=False):
        par = np.clip(np.asarray(par, dtype=float), -6.0, 6.0)               # parameters live in [e^-6, e^6]
        lk, lw, lh, lb, lg, lr = par[:6]
        kap, wv, wh, bt, lamg, r0 = np.exp([lk, lw, lh, lb, lg, lr])
        mult = np.exp(np.abs(par[6:6 + nE])) if full else np.ones(nE)          # per-edge multipliers >= 1
        w = np.where(vert, wv, wh) * mult
        kap_i = np.where(base, kap, 0.0)
        lamg_e = lamg * (np.exp(np.abs(par[6 + nE:6 + 2 * nE])) if full else np.ones(nE))
        beta = bt * np.ones(nP)
        try:
            lt = np.linalg.eigvalsh(tangential_block(V, E, et, P, layer, w, beta, lamg_e, kap_i, r0))[0]
        except np.linalg.LinAlgError:
            return 1e6
        bound = min(kap / 2, w[vert].min() / 2, lamg_e.min() / (1 + r0 ** 2))
        return lt / bound

    for trial in range(300):
        x0 = rng.uniform(-4, 4, 6)
        r = ratio(x0)
        if r < worst[0]:
            worst = (r, (L, x0.copy()))
    # local refinement from the best scalar point, then with per-edge multipliers
    x0 = worst[1][1] if worst[1][0] == L else rng.uniform(-4, 4, 6)
    res = minimize(lambda p: ratio(p), x0, method="Nelder-Mead", options={"maxiter": 4000, "xatol": 1e-6, "fatol": 1e-9})
    if res.fun < worst[0]:
        worst = (res.fun, (L, res.x.copy()))
    xf = np.r_[res.x, 0.01 * rng.standard_normal(2 * nE)]
    res2 = minimize(lambda p: ratio(p, True), xf, method="Powell", options={"maxiter": 20000, "xtol": 1e-5, "ftol": 1e-9})
    print("  L=%d: min ratio scalar params %.6f ; with per-edge multipliers (Powell) %.6f ; parameters (kappa, w_perp, w_h, beta, lam_g, r0) at optimum = %s" % (
        L, res.fun, res2.fun, np.round(np.exp(np.clip(res.x, -6, 6)), 4)))
    if res2.fun < worst[0]:
        worst = (res2.fun, (L, res2.x.copy()))
print("  overall minimum ratio found: %.6f (theorem requires >= 1)" % worst[0])
# tightness: the kappa/2 term is attained up to the factor (#base sites / V) * 2 as kappa -> 0
for L in (4, 8):
    V, E, et, el, P, pt, pl, layer, Z = pyramid(L, L)
    vert = np.array([t == 'v' for t in et])
    kap = 1e-4
    lt = np.linalg.eigvalsh(tangential_block(V, E, et, P, layer, np.ones(len(E)), np.ones(len(P)),
                                             0.5714 * np.ones(len(E)), np.where(layer == 0, kap, 0.0), 1.0))[0]
    print("  tightness, L=%d, kappa=1e-4: lam_tan/(kappa/2) = %.4f ; 2*N0/V = %.4f (test vector xi = const)" % (
        L, lt / (kap / 2), 2 * np.sum(layer == 0) / V))
