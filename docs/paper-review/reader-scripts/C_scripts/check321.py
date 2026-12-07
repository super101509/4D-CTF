import numpy as np
from scipy.integrate import solve_ivp
from scipy.stats import special_ortho_group
d=6
def run(edges, nn, A, lam=0.5, gam=0.3, T=6.0, inp=0, out=None):
    # edges: list of (i,j,Uij) meaning term ||phi_i - Uij phi_j||^2
    out = nn-1 if out is None else out
    def rhs(t,y):
        P=y[:nn*d].reshape(nn,d); V=y[nn*d:].reshape(nn,d)
        F=np.zeros_like(P)
        for (i,j,U) in edges:
            r=P[i]-U@P[j]; F[i]-=r; F[j]+=U.T@r
        nr=np.sum(P**2,1)[:,None]
        F-= lam*(nr-1)*P + P@A.T
        F-= gam*V
        return np.concatenate([V.ravel(),F.ravel()])
    cols=[]
    for a in range(d):
        y0=np.zeros(2*nn*d); y0[inp*d+a]=1.0
        s=solve_ivp(rhs,[0,T],y0,rtol=1e-11,atol=1e-13)
        cols.append(s.y[out*d:(out+1)*d,-1])
    Phi=np.array(cols).T
    nrm=np.linalg.norm(Phi,axis=0)
    return Phi/nrm, nrm.max()/nrm.min()
rs=np.random.RandomState(1)
Us=[special_ortho_group.rvs(d,random_state=rs) for _ in range(4)]
# path 0-1-2-3-4 ; edge term ||phi_{i+1} - U phi_i|| means phi_{i+1} ~ U phi_i
path=[(i+1,i,Us[i]) for i in range(4)]
Q=Us[3]@Us[2]@Us[1]@Us[0]
Urec,spread=run(path,5,0.1*np.eye(d)); print("path isotropic: ||Urec-Q||=",np.linalg.norm(Urec-Q)," spread",spread)
Urec,spread=run(path,5,np.diag(np.linspace(0.05,2.0,d))); print("path anisotropic: ||Urec-Q||=",np.linalg.norm(Urec-Q)," spread",spread)
# diamond: 0->1->3 and 0->2->3 with different holonomies
W=[special_ortho_group.rvs(d,random_state=rs) for _ in range(4)]
diamond=[(1,0,W[0]),(3,1,W[1]),(2,0,W[2]),(3,2,W[3])]
Q1=W[1]@W[0]; Q2=W[3]@W[2]
Urec,spread=run(diamond,4,0.1*np.eye(d),out=3)
print("diamond (non-flat loop) isotropic: orthogonality defect ||Urec^T Urec - I||=",np.linalg.norm(Urec.T@Urec-np.eye(d)), " dist to Q1:",np.linalg.norm(Urec-Q1)," to Q2:",np.linalg.norm(Urec-Q2))
