import numpy as np
from scipy.linalg import expm
from scipy.stats import special_ortho_group
def skew(X): return 0.5*(X-X.T)
def gradV(U):
    M=U.T@(U**3); return -U@skew(M)
rng=np.random.default_rng(11)
def go(U):
    for _ in range(4000):
        G=gradV(U); U=U@np.linalg.solve(np.eye(6)+0.15*(U.T@G), np.eye(6)-0.15*(U.T@G))
        if np.linalg.norm(G)<1e-11: break
    return U
th=np.radians(44.9); bad=0; N=0
# random frames, all three planes at th
for tr in range(1500):
    Q=special_ortho_group.rvs(6,random_state=int(rng.integers(1e9)))
    B=np.zeros((6,6))
    for k in range(3): B[2*k,2*k+1]=-th; B[2*k+1,2*k]=th
    U=go(expm(Q@B@Q.T)); N+=1
    if not np.allclose(U,np.eye(6),atol=1e-5): bad+=1
# structured single planes
vecs=[]
E=np.eye(6)
cands=[E[0],E[1],(E[0]+E[1])/np.sqrt(2),(E[1]+E[2])/np.sqrt(2),(E[2]-E[3])/np.sqrt(2),(E[1]+E[2]+E[3])/np.sqrt(3),np.ones(6)/np.sqrt(6),(E[2]+E[3]+E[4]+E[5])/2]
for a in cands:
    for b in cands:
        bb=b-(b@a)*a
        if np.linalg.norm(bb)<1e-6: continue
        bb/=np.linalg.norm(bb)
        K=np.outer(bb,a)-np.outer(a,bb)
        U=go(expm(th*K)); N+=1
        if not np.allclose(U,np.eye(6),atol=1e-5): bad+=1; print("structured counterexample", a, bb)
print(f"trials={N}, not returning to I: {bad}")
