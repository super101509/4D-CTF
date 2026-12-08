"""Library extracted from vd1_counts.py: build() and straight_cut()."""
import numpy as np
import networkx as nx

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


