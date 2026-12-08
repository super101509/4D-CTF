"""Chapter 7, section 7.1 -- referee checks (B09) complementing t7_mhfatrg.py.

R1  Haar-sign census on non-dyadic bases (ceiling coarsening): which parents have 1, 2 or 4 children and
    which of them have sum(eps) != 0 for eps = (-1)^(alpha+beta).  Claim tested: ONLY single-child parents
    are unbalanced (2-child blocks are balanced automatically).
R2  null space of the linearised strain operator with +-1 signs on bases WITHOUT single-child parents
    (6x4, 12x8) vs bases WITH them (6x6, 10x6): flat modes survive iff no single-child parent exists.
R3  four readings of the v2.0 Higgs rule 'lambda^(1)=0 on the wavelet slot' evaluated on the flat
    configuration (T1/T2/T3, K0=(1,2,2)):
      head-literal : (lambda/4)(|phi^a|^2-1)^2 per head, lambda>0 on base heads and every slot-0 head
      head-chain   : per head, lambda>0 only on pure-scaling-chain heads (slot string 0^z)
      slot-block   : per (sector, vertex): base level -> whole sector fibre; z>=1 -> slot-0 block
                     (all slot-0 heads concatenated), slot-1 block lambda=0
      sector-vertex: per (sector, vertex) on the whole sector fibre
    Only head-literal is frustrated.
R4  first Betti numbers of the head complexes (open boundary): b0 = number of root heads, b1 = 0
    (necessary condition for 'flat => pure gauge'; the chapter proves pi_1 = 0).
R5  exact minimum balanced bisection by MILP (scipy/HiGHS): T-A pyramid (two-slot vertical capacity)
    for L = 4, 8, 16 and the T2 typing of the chapter's example (dims 8, K0=(1,2,2)) for L = 4, 8,
    compared with the mid-plane formulas (p+2) L d0 and (p+2) L D + (2L+2) D_m.
Run:  OMP_NUM_THREADS=1 python3 -I t7_ref_mhfatrg.py
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # no __pycache__ next to the scripts or in the cwd
import numpy as np  # noqa: E402
from t7_mhfatrg import Model, build_forest, levels, SECTORS  # noqa: E402


# ----------------------------------------------------------------------------- R1
def census(X0, Y0):
    lev = levels(X0, Y0)
    out = {1: [0, 0], 2: [0, 0], 3: [0, 0], 4: [0, 0]}   # nchildren -> [count, unbalanced]
    for z in range(1, len(lev)):
        Xc, Yc = lev[z - 1]
        X, Y = lev[z]
        for x in range(X):
            for y in range(Y):
                ab = [(a, b) for a in (0, 1) for b in (0, 1) if 2 * x + a < Xc and 2 * y + b < Yc]
                s = sum((-1) ** (a + b) for (a, b) in ab)
                out[len(ab)][0] += 1
                out[len(ab)][1] += int(s != 0)
    return out


# ----------------------------------------------------------------------------- R3
def higgs_readings(M, phi, lam=1.0):
    E = dict(head_literal=0.0, head_chain=0.0, slot_block=0.0, sector_vertex=0.0)
    blocks = {}
    for (s, z, x, y, a), v in phi.items():
        if s == "sig":
            continue                      # lambda_sig = 0 in v2.0
        hd = M.F[s][z][a]
        if z == 0 or hd["sg"] == 0:
            E["head_literal"] += 0.25 * lam * (v @ v - 1.0) ** 2
        if all(t == 0 for t in hd["string"]):
            E["head_chain"] += 0.25 * lam * (v @ v - 1.0) ** 2
        key = (s, z, x, y)
        b = blocks.setdefault(key, [0.0, 0.0])
        b[0] += v @ v
        if z == 0 or hd["sg"] == 0:
            b[1] += v @ v
    return E, blocks


def block_energy(blocks, which, lam=1.0):
    k = 0 if which == "sector_vertex" else 1
    return sum(0.25 * lam * (b[k] - 1.0) ** 2 for b in blocks.values())


# ----------------------------------------------------------------------------- R4
def head_complex_betti(X0, Y0, typing, sector):
    """Vertices (z,x,y,a); edges: horizontal (heads with hor) + vertical (active heads);
    2-cells: horizontal plaquettes, intra-block triangles, cross-block trapezoids."""
    K0 = {"sig": 1, "mem": 1, "comp": 1}
    lev = levels(X0, Y0)
    F = build_forest(typing, K0, len(lev))[sector]
    V = {}
    for z, (X, Y) in enumerate(lev):
        for a in range(len(F[z])):
            for x in range(X):
                for y in range(Y):
                    V[(z, x, y, a)] = len(V)
    E = {}

    def add_edge(u, w):
        key = (u, w) if V[u] < V[w] else (w, u)
        if key not in E:
            E[key] = len(E)

    def children(x, y, z):
        Xc, Yc = lev[z - 1]
        return {(a, b): (2 * x + a, 2 * y + b) for a in (0, 1) for b in (0, 1)
                if 2 * x + a < Xc and 2 * y + b < Yc}

    for z, (X, Y) in enumerate(lev):
        for a, hd in enumerate(F[z]):
            if hd["hor"]:
                for x in range(X):
                    for y in range(Y):
                        if x + 1 < X:
                            add_edge((z, x, y, a), (z, x + 1, y, a))
                        if y + 1 < Y:
                            add_edge((z, x, y, a), (z, x, y + 1, a))
            if z >= 1 and hd["active"]:
                h = hd["src"]
                for x in range(X):
                    for y in range(Y):
                        for c in children(x, y, z).values():
                            add_edge((z, x, y, a), (z - 1, c[0], c[1], h))
    cells = []                                   # list of vertex cycles

    def has(u, w):
        return ((u, w) if V[u] < V[w] else (w, u)) in E

    for z, (X, Y) in enumerate(lev):
        for a, hd in enumerate(F[z]):
            if hd["hor"]:
                for x in range(X - 1):
                    for y in range(Y - 1):
                        cells.append([(z, x, y, a), (z, x + 1, y, a), (z, x + 1, y + 1, a), (z, x, y + 1, a)])
            if z == 0 or not hd["active"]:
                continue
            h = hd["src"]
            for x in range(X):
                for y in range(Y):
                    ch = children(x, y, z)
                    P = (z, x, y, a)
                    for (ab1, ab2) in (((0, 0), (1, 0)), ((0, 1), (1, 1)), ((0, 0), (0, 1)), ((1, 0), (1, 1))):
                        if ab1 in ch and ab2 in ch:
                            c1 = (z - 1,) + ch[ab1] + (h,)
                            c2 = (z - 1,) + ch[ab2] + (h,)
                            if has(c1, c2):
                                cells.append([P, c1, c2])
                    for (dx, dy) in ((1, 0), (0, 1)):
                        if x + dx >= X or y + dy >= Y or not hd["hor"]:
                            continue
                        chp = children(x + dx, y + dy, z)
                        pairs = ([((1, b), (0, b)) for b in (0, 1)] if dx == 1 else [((a2, 1), (a2, 0)) for a2 in (0, 1)])
                        Pp = (z, x + dx, y + dy, a)
                        for (abc, abcp) in pairs:
                            if abc in ch and abcp in chp:
                                c = (z - 1,) + ch[abc] + (h,)
                                cp = (z - 1,) + chp[abcp] + (h,)
                                if has(c, cp):
                                    cells.append([P, Pp, cp, c])
    nV, nE, nC = len(V), len(E), len(cells)
    D1 = np.zeros((nV, nE))
    for (u, w), k in E.items():
        D1[V[u], k] = -1.0
        D1[V[w], k] = 1.0
    D2 = np.zeros((nE, nC))
    for k, cyc in enumerate(cells):
        for i in range(len(cyc)):
            u, w = cyc[i], cyc[(i + 1) % len(cyc)]
            key = (u, w) if V[u] < V[w] else (w, u)
            D2[E[key], k] += 1.0 if key == (u, w) else -1.0
    r1 = np.linalg.matrix_rank(D1)
    r2 = np.linalg.matrix_rank(D2) if nC else 0
    assert np.abs(D1 @ D2).max() == 0.0
    return dict(V=nV, E=nE, C=nC, b0=nV - r1, b1=nE - r1 - r2, roots=len(F[0]))


# ----------------------------------------------------------------------------- R5
def capacity_graph(L, typing, K0, dims):
    """Edge capacities of the head-resolved pyramid (open boundary): horizontal edge at level z carries
    sum_s d_s * #(heads with horizontal links); vertical edge child(z-1)->parent(z) carries
    sum_s d_s * #(active parent heads at level z)."""
    lev = levels(L, L)
    F = build_forest(typing, K0, len(lev))
    hcap = [sum(dims[s] * sum(1 for hd in F[s][z] if hd["hor"]) for s in SECTORS) for z in range(len(lev))]
    vcap = [0] + [sum(dims[s] * sum(1 for hd in F[s][z] if hd["active"]) for s in SECTORS)
                  for z in range(1, len(lev))]
    nodes, edges = {}, []
    for z, (X, Y) in enumerate(lev):
        for x in range(X):
            for y in range(Y):
                nodes[(z, x, y)] = len(nodes)
    for z, (X, Y) in enumerate(lev):
        for x in range(X):
            for y in range(Y):
                if x + 1 < X:
                    edges.append((nodes[(z, x, y)], nodes[(z, x + 1, y)], hcap[z]))
                if y + 1 < Y:
                    edges.append((nodes[(z, x, y)], nodes[(z, x, y + 1)], hcap[z]))
                if z >= 1:
                    Xc, Yc = lev[z - 1]
                    for a in (0, 1):
                        for b in (0, 1):
                            if 2 * x + a < Xc and 2 * y + b < Yc:
                                edges.append((nodes[(z, x, y)], nodes[(z - 1, 2 * x + a, 2 * y + b)], vcap[z]))
    apex = nodes[(len(lev) - 1, 0, 0)]
    return len(nodes), edges, apex


def milp_bisection(nV, edges, apex, time_limit=200, apex_side=0):
    """Minimum cut with exactly nV//2 vertices on side x=1.  nV is odd here, so the two sides have
    different sizes; apex_side=0 puts the apex on the larger side (x=0), apex_side=1 on the smaller
    side (x=1).  The true balanced optimum is the minimum over both placements (fixing the apex on one
    side is a valid symmetry reduction only when nV is even)."""
    import scipy.sparse as sp
    from scipy.optimize import milp, LinearConstraint, Bounds
    nE = len(edges)
    c = np.concatenate([np.zeros(nV), np.array([w for _, _, w in edges], float)])
    rows, cols, vals = [], [], []
    r = 0
    for k, (u, v, _) in enumerate(edges):
        rows += [r, r, r]; cols += [nV + k, u, v]; vals += [1, -1, 1]; r += 1
        rows += [r, r, r]; cols += [nV + k, u, v]; vals += [1, 1, -1]; r += 1
    A = sp.csr_matrix((vals, (rows, cols)), shape=(r, nV + nE))
    bal = np.concatenate([np.ones(nV), np.zeros(nE)])[None, :]
    lb, ub = np.zeros(nV + nE), np.ones(nV + nE)
    if apex_side == 0:
        ub[apex] = 0.0
    else:
        lb[apex] = 1.0
    cons = [LinearConstraint(A, lb=0, ub=np.inf), LinearConstraint(bal, lb=nV // 2, ub=nV // 2)]
    integ = np.concatenate([np.ones(nV), np.zeros(nE)])
    t0 = time.time()
    res = milp(c, constraints=cons, bounds=Bounds(lb, ub), integrality=integ,
               options={"time_limit": time_limit, "disp": False, "mip_rel_gap": 0.0})
    return res, time.time() - t0


def main():
    rng = np.random.default_rng(7)
    print("=" * 78)
    print("R1. Haar-sign census, eps=(-1)^(alpha+beta): parents by #children -> [count, #unbalanced]")
    for (X0, Y0) in ((6, 6), (6, 4), (5, 7), (10, 6), (12, 12), (15, 15), (257, 257), (1024, 1)):
        c = census(X0, Y0)
        print(f"  {X0}x{Y0}: " + ", ".join(f"{k} children: {v}" for k, v in c.items() if v[0]))

    print("=" * 78)
    print("R2. null dimension of the linearised strain operator, T2, +-1 signs vs zero-mean signs")
    K0s = {"sig": 1, "mem": 1, "comp": 1}
    dimss = {"sig": 2, "mem": 2, "comp": 2}
    for (X0, Y0) in ((6, 4), (12, 8), (6, 6), (10, 6)):
        c = census(X0, Y0)
        for mode in ("pm", "zm"):
            M = Model(X0, Y0, "T2", K0s, dimss, rng, eps_mode=mode)
            g = M.random_gauge()
            Uh, Uv = M.pure_gauge_links(g)
            D, n = M.residual_matrix(Uh, Uv)
            sv = np.linalg.svd(D, compute_uv=False)
            sv = np.concatenate([sv, np.zeros(max(0, n - len(sv)))])
            null = int(np.sum(sv < 1e-9 * sv.max()))
            print(f"  {X0}x{Y0} (single-child parents: {c[1][0]}) signs={mode}: null dim = {null} (d0 = 6);"
                  f" next singular value {np.sort(sv)[null]:.2e}")

    print("=" * 78)
    print("R3. Higgs readings on the flat configuration (8x8, K0=(1,2,2), dims 3; lambda = 1)")
    K0 = {"sig": 1, "mem": 2, "comp": 2}
    dims = {"sig": 3, "mem": 3, "comp": 3}
    for typing in ("T1", "T2", "T3"):
        M = Model(8, 8, typing, K0, dims, rng)
        g = M.random_gauge()
        phi_head = M.flat_config(g)                       # unit base vectors: per-head readings
        E_head, _ = higgs_readings(M, phi_head)
        # block readings: base vectors scaled so that sum_b |x_b|^2 = 1 in each sector
        phi_blk = {k: v / np.sqrt(K0[k[0]]) for k, v in phi_head.items()}
        _, blocks = higgs_readings(M, phi_blk)
        print(f"  {typing}: head-literal {E_head['head_literal']:.4f} | head-chain {E_head['head_chain']:.1e} |"
              f" slot-block {block_energy(blocks, 'slot_block'):.1e} | sector-vertex {block_energy(blocks, 'sector_vertex'):.1e}")

    print("=" * 78)
    print("R4. Betti numbers of the head complexes (open boundary)")
    for typing in ("T1", "T2"):
        for sector in ("comp", "mem"):
            for (X0, Y0) in ((4, 4), (8, 8), (6, 6)):
                b = head_complex_betti(X0, Y0, typing, sector)
                print(f"  {typing} {sector:4s} {X0}x{Y0}: V={b['V']}, E={b['E']}, 2-cells={b['C']}: b0={b['b0']}"
                      f" (root heads {b['roots']}), b1={b['b1']}")

    print("=" * 78)
    print("R5. exact minimum balanced bisection (MILP, HiGHS), open boundary; |side 1| = floor(V/2).")
    print("    V is odd, so the apex is placed on the larger side (a) and on the smaller side (b) in two")
    print("    separate solves; the balanced optimum is min(a, b).")
    for L in (4, 8, 16):
        p = L.bit_length() - 1
        K0u = {"sig": 1, "mem": 0, "comp": 0}
        nV, edges, apex = capacity_graph(L, "T2", K0u, {"sig": 1, "mem": 1, "comp": 1})
        ra, dta = milp_bisection(nV, edges, apex, apex_side=0)
        rb, dtb = milp_bisection(nV, edges, apex, apex_side=1)
        print(f"  T-A (d0=1, two-slot vertical) L={L:2d}: V={nV}, MILP (a) {ra.fun:.6f} [status {ra.status}, {dta:.1f}s],"
              f" (b) {rb.fun:.6f} [status {rb.status}, {dtb:.1f}s], min {min(ra.fun, rb.fun):.6f};"
              f" mid-plane (p+2)L = {(p + 2) * L}; v1.1 pL = {p * L}")
    K0c = {"sig": 1, "mem": 2, "comp": 2}
    dimsc = {"sig": 8, "mem": 8, "comp": 8}
    for L in (4, 8):
        p = L.bit_length() - 1
        nV, edges, apex = capacity_graph(L, "T2", K0c, dimsc)
        ra, dta = milp_bisection(nV, edges, apex, apex_side=0)
        rb, dtb = milp_bisection(nV, edges, apex, apex_side=1)
        D, Dm = 24, 16
        print(f"  T2 (dims 8, K0=(1,2,2)) L={L}: MILP (a) {ra.fun:.6f} [status {ra.status}, {dta:.1f}s],"
              f" (b) {rb.fun:.6f} [status {rb.status}, {dtb:.1f}s], min {min(ra.fun, rb.fun):.6f};"
              f" mid-plane formula (p+2)LD+(2L+2)D_m = {(p + 2) * L * D + (2 * L + 2) * Dm}")


if __name__ == "__main__":
    main()
