import os
import sys, math, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import networkx as nx
from complex import build, cell_faces, face_edges

def check(X0, Y0, do_diam=True):
    K = build(X0, Y0)
    V, Eh, Ev = K['V'], K['Eh'], K['Ev']
    Z, N = K['Z'], K['N']
    nV = len(V); bound = 4/3*N + 2*(X0+Y0) + Z
    G = nx.Graph(); G.add_nodes_from(V); G.add_edges_from(Eh + Ev)
    degs = dict(G.degree()); maxdeg = max(degs.values())
    diam = nx.diameter(G) if do_diam else None
    allF = K['Psq']+K['Ptri']+K['Ptrap']
    Fkey = {frozenset(f): f for f in allF}
    assert len(Fkey) == len(allF)
    Eset = {frozenset(e) for e in Eh+Ev}
    # every face's sides are edges
    for f in allF:
        for e in face_edges(f): assert e in Eset
    cells = K['CA']+K['CB']+K['CC']
    use = {k: 0 for k in Fkey}
    nfaces = {'A': set(), 'B': set(), 'C': set()}
    sphere_ok = True
    for cell in cells:
        fs = cell_faces(K, cell)
        nfaces[cell[0]].add(len(fs))
        ecount = {}
        for f in fs:
            assert frozenset(f) in Fkey, (cell, f)
            use[frozenset(f)] += 1
            for e in face_edges(f): ecount[e] = ecount.get(e, 0) + 1
        verts = set(v for f in fs for v in f)
        chi_b = len(verts) - len(ecount) + len(fs)
        if chi_b != 2 or any(c != 2 for c in ecount.values()): sphere_ok = False
    chi = nV - len(Eh) - len(Ev) + len(allF) - len(cells)
    return dict(X0=X0, Y0=Y0, N=N, Z=Z, V=nV, V_over_N=round(nV/N, 4), bound=round(bound, 2), V_lt_bound=nV < bound,
                E_h=len(Eh), E_v=len(Ev), P_sq=len(K['Psq']), P_tri=len(K['Ptri']), P_trap=len(K['Ptrap']),
                C_A=len(K['CA']), C_B=len(K['CB']), C_C=len(K['CC']), maxdeg=maxdeg,
                n_deg9=sum(1 for d in degs.values() if d == 9),
                diam=diam, diam_bound=2*(Z-1), faces_per_cell={k: sorted(v) for k, v in nfaces.items()},
                face_use=(min(use.values()) if use else None, max(use.values()) if use else None),
                cell_boundaries_are_spheres=sphere_ok, euler_char=chi)

if __name__ == '__main__':
    for (X0, Y0) in [(1,1),(2,1),(2,2),(3,3),(4,4),(5,3),(7,7),(8,8),(15,15),(16,16),(17,17),(33,20),(64,64),(100,1),(257,3),(256,256)]:
        r = check(X0, Y0, do_diam=(X0*Y0 <= 5000))
        print(r)
