import numpy as np
from scipy.linalg import expm
from scipy.stats import special_ortho_group
def skew(X): return 0.5*(X-X.T)
def V(U): return 0.25*(U.shape[0]-np.sum(U**4))
def gradV(U):
    M=U.T@(U**3); return -U@skew(M)
def cayley_step(U,Om):
    d=U.shape[0]; I=np.eye(d)
    return U@np.linalg.solve(I+0.5*Om, I-0.5*Om)
res={}
for d,ntr in [(6,200),(8,150),(10,100)]:
    bad=0; Vs=[]
    for s in range(ntr):
        U=special_ortho_group.rvs(d,random_state=1000*d+s)
        eta=0.5
        for it in range(20000):
            G=gradV(U); Om=U.T@G
            n=np.linalg.norm(Om)
            if n<1e-10: break
            U=cayley_step(U,eta*Om)
        v=V(U); Vs.append(v)
        if v>1e-8: bad+=1; print(f"d={d} seed={s}: V={v:.6f} |grad|={n:.2e} iters={it}")
    print(f"d={d}: {ntr} starts, non-global endpoints={bad}, max V={max(Vs):.2e}")
