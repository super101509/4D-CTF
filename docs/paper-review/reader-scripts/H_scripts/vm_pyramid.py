import numpy as np, scipy.linalg as sla, itertools, sys

def build(D, L, w0=1.0, eta=1.0, tau0=1.0, mode="volmatched", horiz=True, vert_conv="child"):
    # levels z=0..Z-1, Z=log2 L + 1
    Z = int(np.log2(L)) + 1
    idx = {}
    nodes = []
    for z in range(Z):
        n = L // (2**z)
        for coords in itertools.product(range(n), repeat=D):
            idx[(z,)+coords] = len(nodes); nodes.append((z,)+coords)
    N = len(nodes)
    K = np.zeros((N,N)); m = np.zeros(N)
    def V(z): return (2**(D*z)) if mode=="volmatched" else 1.0
    def addedge(i,j,w):
        K[i,i]+=w; K[j,j]+=w; K[i,j]-=w; K[j,i]-=w
    for node in nodes:
        z = node[0]; c = node[1:]
        i = idx[node]
        m[i] = V(z)*tau0**2
        n = L // (2**z)
        if horiz:
            for d in range(D):
                if c[d]+1 < n:
                    c2 = list(c); c2[d]+=1
                    addedge(i, idx[(z,)+tuple(c2)], V(z)*w0)
        if z+1 < Z:
            p = (z+1,)+tuple(x//2 for x in c)
            if vert_conv=="child":
                w = eta*V(z)*w0
            else:  # parent-indexed /4 (eq 3.16 style): w_perp(z)/b^D with z child level
                w = eta*V(z)*w0/(2**D)
            addedge(i, idx[p], w)
    return K, m, nodes

def eigs(K, m):
    Mi = 1/np.sqrt(m)
    A = (Mi[:,None]*K)*Mi[None,:]
    ev = np.linalg.eigvalsh(A)
    return ev

for (D,L) in [(1,256),(2,32),(1,8),(1,16),(2,8),(2,16)]:
    for mode in ["volmatched","const"]:
        for vc in ["child","quarter"]:
            if mode=="const" and vc=="quarter": continue
            K,m,nodes = build(D,L,mode=mode,vert_conv=vc)
            ev = eigs(K,m)
            print(f"D={D} L={L} mode={mode} vert={vc}: N={len(m)} lam1={ev[0]:.3e} lam2={ev[1]:.5f} lammax={ev[-1]:.4f}")
