"""Build the multiscale b_rg=2 cellular complex K of Definition 3.1 (4D-CTF v1.1)."""
import math, itertools

def build(X0, Y0):
    L = max(X0, Y0); N = X0 * Y0
    Z = math.ceil(math.log2(L)) + 1 if L > 1 else 1
    Xz = [math.ceil(X0 / 2**z) for z in range(Z)]
    Yz = [math.ceil(Y0 / 2**z) for z in range(Z)]
    V = [(x, y, z) for z in range(Z) for x in range(Xz[z]) for y in range(Yz[z])]
    Vset = set(V)
    Eh, Ev = [], []
    for z in range(Z):
        for x in range(Xz[z]):
            for y in range(Yz[z]):
                if x + 1 < Xz[z]: Eh.append(((x, y, z), (x + 1, y, z)))
                if y + 1 < Yz[z]: Eh.append(((x, y, z), (x, y + 1, z)))
    def ch(P):
        X, Y, zz = P
        return [(2*X+a, 2*Y+b, zz-1) for a in (0, 1) for b in (0, 1) if (2*X+a, 2*Y+b, zz-1) in Vset]
    for z in range(1, Z):
        for X in range(Xz[z]):
            for Y in range(Yz[z]):
                for c in ch((X, Y, z)): Ev.append(((X, Y, z), c))
    parent = lambda c: (c[0]//2, c[1]//2, c[2]+1)
    Psq, Ptri, Ptrap = [], [], []   # faces stored as cyclic vertex tuples
    for z in range(Z):
        for x in range(Xz[z]-1):
            for y in range(Yz[z]-1):
                Psq.append(((x,y,z),(x+1,y,z),(x+1,y+1,z),(x,y+1,z)))
    for z in range(1, Z):
        for X in range(Xz[z]):
            for Y in range(Yz[z]):
                P = (X, Y, z); cs = ch(P)
                for c1, c2 in itertools.combinations(cs, 2):
                    if abs(c1[0]-c2[0]) + abs(c1[1]-c2[1]) == 1:
                        Ptri.append((P, c1, c2))
    for (P, Pp) in [e for e in Eh if e[0][2] >= 1]:
        for c in ch(P):
            for cp in ch(Pp):
                if abs(c[0]-cp[0]) + abs(c[1]-cp[1]) == 1:
                    Ptrap.append((P, c, cp, Pp))
    CA, CB, CC = [], [], []
    for sq in Psq:
        z = sq[0][2]
        if z == Z-1: continue
        pars = {parent(v) for v in sq}
        t = {1: 'A', 2: 'B', 4: 'C'}[len(pars)]
        {'A': CA, 'B': CB, 'C': CC}[t].append((t, sq))
    return dict(L=L, N=N, Z=Z, Xz=Xz, Yz=Yz, V=V, Eh=Eh, Ev=Ev, Psq=Psq, Ptri=Ptri, Ptrap=Ptrap,
                CA=CA, CB=CB, CC=CC, ch=ch, parent=parent)

def cell_faces(K, cell):
    """Faces (cyclic vertex tuples) of a 3-cell whose bottom fine square is sq."""
    typ, sq = cell
    par = K['parent']
    faces = [sq]
    for u, v in [(sq[0],sq[1]),(sq[1],sq[2]),(sq[2],sq[3]),(sq[3],sq[0])]:
        pu, pv = par(u), par(v)
        faces.append((pu, u, v) if pu == pv else (pu, u, v, pv))
    if typ == 'C':
        faces.append(tuple(par(x) for x in sq))
    return faces

def face_edges(f):
    return [frozenset((f[i], f[(i+1) % len(f)])) for i in range(len(f))]
