# Plausibility check of Thm 4.8(4)/A.19 numerics: does an 8x8 Haar-SO(4) gauge-Higgs energy
# E = c^2/2 sum_<ij> ||phi_i - U_ij phi_j||^2 + sum_i lam/4 (||phi_i||^2-1)^2 have many distinct local minima?
# (c^2 and boundary conditions are not given in the paper; we scan a few.)
import numpy as np
from scipy.optimize import minimize
from scipy.stats import special_ortho_group
def build(L, seed, periodic=True):
    rng=np.random.default_rng(seed)
    edges=[]
    for x in range(L):
        for y in range(L):
            i=x*L+y
            for dx,dy in ((1,0),(0,1)):
                xx,yy=x+dx,y+dy
                if not periodic and (xx>=L or yy>=L): continue
                j=(xx%L)*L+(yy%L)
                edges.append((i,j))
    U=special_ortho_group.rvs(4,size=len(edges),random_state=rng)
    return np.array(edges),U
def energy_grad(z,edges,U,c2,lam,N):
    phi=z.reshape(N,4)
    i,j=edges[:,0],edges[:,1]
    diff=phi[i]-np.einsum('eab,eb->ea',U,phi[j])
    E=0.5*c2*np.sum(diff**2)
    g=np.zeros_like(phi)
    np.add.at(g,i,c2*diff)
    np.add.at(g,j,-c2*np.einsum('eba,eb->ea',U,diff))
    r2=np.sum(phi**2,axis=1)
    E+=lam/4*np.sum((r2-1)**2)
    g+=lam*(r2-1)[:,None]*phi
    return E,g.ravel()
L=8; N=L*L; lam=4.0
for periodic in (True,False):
  for c2 in (0.25,1.0,4.0):
    edges,U=build(L,seed=1,periodic=periodic)
    rng=np.random.default_rng(123)
    Es=[]
    for k in range(15):
        z0=rng.normal(size=N*4)*0.5
        res=minimize(energy_grad,z0,args=(edges,U,c2,lam,N),jac=True,method='L-BFGS-B',options={'maxiter':20000,'gtol':1e-10,'ftol':1e-15})
        Es.append(res.fun)
    Es=np.array(Es); distinct=np.unique(np.round(Es,5))
    print(f"periodic={periodic} c2={c2}: Emin={Es.min():.4f} Emax={Es.max():.4f} spread={Es.max()-Es.min():.4f} distinct minima(1e-5)={len(distinct)}/15")
