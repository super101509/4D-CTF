import os
import numpy as np, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scipy.optimize import minimize
import importlib.util
spec=importlib.util.spec_from_file_location("hg",os.path.join(os.path.dirname(os.path.abspath(__file__)), 'haar_glass_minima.py'))
# re-define (avoid re-running main loop of the other script)
from scipy.stats import special_ortho_group
def build(L, seed, periodic=True):
    rng=np.random.default_rng(seed); edges=[]
    for x in range(L):
        for y in range(L):
            i=x*L+y
            for dx,dy in ((1,0),(0,1)):
                xx,yy=x+dx,y+dy
                if not periodic and (xx>=L or yy>=L): continue
                edges.append((i,(xx%L)*L+(yy%L)))
    return np.array(edges), special_ortho_group.rvs(4,size=len(edges),random_state=rng)
def eg(z,edges,U,c2,lam,N):
    phi=z.reshape(N,4); i,j=edges[:,0],edges[:,1]
    diff=phi[i]-np.einsum('eab,eb->ea',U,phi[j]); E=0.5*c2*np.sum(diff**2)
    g=np.zeros_like(phi); np.add.at(g,i,c2*diff); np.add.at(g,j,-c2*np.einsum('eba,eb->ea',U,diff))
    r2=np.sum(phi**2,axis=1); E+=lam/4*np.sum((r2-1)**2); g+=lam*(r2-1)[:,None]*phi
    return E,g.ravel()
L=8;N=64;lam=4.0;c2=1.0
counts=[];spreads=[]
for inst in range(10):
    edges,U=build(L,seed=100+inst,periodic=True)
    rng=np.random.default_rng(7)
    Es=[minimize(eg,rng.normal(size=N*4)*0.5,args=(edges,U,c2,lam,N),jac=True,method='L-BFGS-B',options={'maxiter':20000,'gtol':1e-10,'ftol':1e-15}).fun for _ in range(15)]
    Es=np.array(Es); counts.append(len(np.unique(np.round(Es,5)))); spreads.append(Es.max()-Es.min())
    print(f"instance {inst}: Emin={Es.min():.4f} Emax={Es.max():.4f} spread={Es.max()-Es.min():.4f} distinct={counts[-1]}/15")
print("distinct-minima counts:",counts)
