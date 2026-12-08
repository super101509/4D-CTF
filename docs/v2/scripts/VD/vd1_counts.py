"""VD-1: exact counts for the MH-FatRG multiscale complex (v2.0 section 2.1).

Model (stated assumptions, b_rg = 2 quadtree, as in v1.1 Def. 3.1 / Thm 5.9):
  * L = 2^p, N = L*L sites at level 0; level z = 0..p has side l_z = L / 2^z (apex z = p is 1 x 1).
  * horizontal edges: 4-nearest-neighbour grid on every level (open boundary by default; periodic optional,
    periodic as a simple graph, so a side-2 torus has its +x/-x neighbours merged);
  * vertical edges: child (x, y, z) -> parent (x // 2, y // 2, z + 1); no other edges.
  * MH-FatRG fibres: K_z = K_0 2^z heads of fixed dimension d_h, so d_z = d_0 2^z (d_0 = K_0 d_h).
  * link storage: a horizontal link at level z stores K_z blocks of d_h x d_h (= d_z d_h numbers);
    a vertical (two-slot, Thm 3.7 of v1.1) link z -> z+1 stores (U^(0), U^(1)) in SO(d_h)^{K_z} x SO(d_h)^{K_z}
    (= 2 d_z d_h numbers).
Prints: V_Omega vs (4N - 1)/3 and 4N/3, degree histogram, matter state, link storage, straight-cut bandwidth,
and heuristic minimum bisections (Kernighan-Lin, spectral) to test that no balanced cut beats the straight one.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import networkx as nx
from collections import Counter


def build(L, periodic=False, d0=1, vert_factor=1):
    p = int(round(np.log2(L)))
    assert 2 ** p == L
    G = nx.Graph()
    for z in range(p + 1):
        l = L >> z
        for x in range(l):
            for y in range(l):
                G.add_node((x, y, z), z=z)
    for z in range(p + 1):
        l = L >> z
        dz = d0 * 2 ** z
        if l >= 2:
            for x in range(l):
                for y in range(l):
                    for (dx, dy) in [(1, 0), (0, 1)]:
                        xx, yy = x + dx, y + dy
                        if periodic:
                            xx %= l; yy %= l
                        elif xx >= l or yy >= l:
                            continue
                        if (xx, yy) != (x, y):
                            G.add_edge((x, y, z), (xx, yy, z), weight=dz, kind='h')
        if z < p:
            for x in range(l):
                for y in range(l):
                    G.add_edge((x, y, z), (x // 2, y // 2, z + 1), weight=vert_factor * dz, kind='v')
    return G, p


def straight_cut(G, L):
    """Vertical plane between columns: at level z, nodes with x < l_z/2 on side A (dyadic aligned)."""
    A = {n for n in G.nodes if n[0] < (L >> n[2]) / 2.0}
    cw = sum(d['weight'] for u, v, d in G.edges(data=True) if (u in A) != (v in A))
    return A, cw


def cut_weight(G, A):
    return sum(d['weight'] for u, v, d in G.edges(data=True) if (u in A) != (v in A))


print("=== counts (open boundary) ===")
print(" L      p  V_Omega   (4N-1)/3   4N/3     maxdeg  degree histogram")
for L in [2, 4, 8, 16, 32, 64, 128, 256]:
    G, p = build(L)
    N = L * L
    V = G.number_of_nodes()
    degs = Counter(dict(G.degree()).values())
    print(f"{L:4d} {p:4d} {V:8d} {(4 * N - 1) / 3:10.1f} {4 * N / 3:9.1f} {max(degs):6d}  {dict(sorted(degs.items()))}")
    assert V == (4 * N - 1) // 3 and V < 4 * N / 3

print("\n=== periodic horizontal grids: max degree ===")
for L in [4, 8, 16, 32]:
    G, p = build(L, periodic=True)
    degs = Counter(dict(G.degree()).values())
    print(f"L={L}: maxdeg={max(degs)}  hist={dict(sorted(degs.items()))}")

print("\n=== MH-FatRG state / storage (d_h = 8, K_0 = 1 -> d_0 = 8) ===")
dh, K0 = 8, 1
d0 = K0 * dh
print(" L    state/(N d0)  2-2^-p    Uh/(2N d0 dh) Uv/(2N d0 dh)  Utot/(2N d0 dh)  4-4/L   [open-boundary exact edge counts]")
for L in [4, 8, 16, 64, 256]:
    p = int(np.log2(L)); N = L * L
    state = sum((L >> z) ** 2 * d0 * 2 ** z for z in range(p + 1))
    # periodic-style counts 2 l^2 horizontal edges per level with l >= 2 (v1.1 B.4 upper bound)
    Uh = sum(2 * (L >> z) ** 2 * (d0 * 2 ** z) * dh for z in range(p))
    Uv = sum((L >> z) ** 2 * 2 * (d0 * 2 ** z) * dh for z in range(p))
    Uh_open = sum(2 * (L >> z) * ((L >> z) - 1) * (d0 * 2 ** z) * dh for z in range(p))
    base = 2 * N * d0 * dh
    print(f"{L:4d}  {state / (N * d0):10.6f}  {2 - 2.0 ** -p:8.6f}  {Uh / base:12.6f} {Uv / base:12.6f}  {(Uh + Uv) / base:14.6f}  {4 - 4 / L:7.4f}"
          f"   open: {(Uh_open + Uv) / base:.6f}")

print("\n=== bisection bandwidth: straight dyadic cut vs heuristics (edge weight = d_z, vertical = d_z) ===")
rng = np.random.default_rng(0)
for L in [8, 16, 32]:
    for periodic in [False, True]:
        G, p = build(L, periodic=periodic, d0=1)
        A, cw = straight_cut(G, L)
        nA, nB = len(A), G.number_of_nodes() - len(A)
        best = np.inf
        # Kernighan-Lin from random balanced starts and from the straight cut
        nodes = list(G.nodes)
        trials = 6 if L < 32 else 3
        for t in range(trials):
            perm = rng.permutation(len(nodes))
            half = len(nodes) // 2
            P0 = ({nodes[i] for i in perm[:half]}, {nodes[i] for i in perm[half:]})
            a, b = nx.algorithms.community.kernighan_lin_bisection(G, partition=P0, max_iter=30, weight='weight', seed=int(t))
            best = min(best, cut_weight(G, a))
        a, b = nx.algorithms.community.kernighan_lin_bisection(G, partition=(A, set(nodes) - A), max_iter=30, weight='weight', seed=1)
        kl_from_straight = cut_weight(G, a)
        # spectral (weighted Fiedler vector, median split) + KL refinement
        Lap = nx.laplacian_matrix(G, nodelist=nodes, weight='weight').toarray().astype(float)
        w, V = np.linalg.eigh(Lap)
        f = V[:, 1]
        order = np.argsort(f)
        S = {nodes[i] for i in order[: len(nodes) // 2]}
        spec = cut_weight(G, S)
        a, b = nx.algorithms.community.kernighan_lin_bisection(G, partition=(S, set(nodes) - S), max_iter=30, weight='weight', seed=2)
        spec_kl = cut_weight(G, a)
        print(f"L={L:3d} periodic={periodic!s:5}: straight cut = {cw:5d} (sides {nA}/{nB}); formula L*log2L*(1 or 2) = "
              f"{L * p * (2 if periodic else 1)}; KL(random starts) best = {best}; KL(from straight) = {kl_from_straight}; "
              f"spectral = {spec}, spectral+KL = {spec_kl}")

print("\n=== constant-d pyramid (d_z = d_0) for comparison: straight cut = sum_z l_z = 2L-2 ===")
for L in [8, 16, 32, 256]:
    p = int(np.log2(L))
    print(f"L={L}: const-d cut = {sum(L >> z for z in range(p))} = 2L-2 = {2 * L - 2}; MH-FatRG cut = {L * p}; ratio = {L * p / (2 * L - 2):.3f}")
