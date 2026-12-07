import numpy as np
from scipy.stats import special_ortho_group
def build(L, seed):
    rng=np.random.default_rng(seed); edges=[]
    for x in range(L):
        for y in range(L):
            for dx,dy in ((1,0),(0,1)):
                edges.append((x*L+y,((x+dx)%L)*L+((y+dy)%L)))
    return np.array(edges), special_ortho_group.rvs(4,size=len(edges),random_state=rng)
def eg(phi,edges,U,c2,lam):
    i,j=edges[:,0],edges[:,1]
    diff=phi[i]-np.einsum('eab,eb->ea',U,phi[j]); E=0.5*c2*np.sum(diff**2)
    g=np.zeros_like(phi); np.add.at(g,i,c2*diff); np.add.at(g,j,-c2*np.einsum('eba,eb->ea',U,diff))
    r2=np.sum(phi**2,axis=1); E+=lam/4*np.sum((r2-1)**2); g+=lam*(r2-1)[:,None]*phi
    return E,g
L=8;N=64;lam=4.0;c2=1.0
edges,U=build(L,seed=100)
for steps in (500,2000,20000,200000):
    rng=np.random.default_rng(11); Es=[]; gn=[]
    for _ in range(15):
        phi=rng.normal(size=(N,4))*0.5
        for t in range(steps):
            E,g=eg(phi,edges,U,c2,lam); phi-=0.02*g
        Es.append(E); gn.append(np.linalg.norm(g))
    Es=np.array(Es)
    print(f"GD steps={steps}: distinct(1e-4)={len(np.unique(np.round(Es,4)))}/15, max|grad|={max(gn):.2e}, Emin={Es.min():.4f} spread={Es.max()-Es.min():.4f}")
