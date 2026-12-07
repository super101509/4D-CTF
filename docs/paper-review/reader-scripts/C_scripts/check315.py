import numpy as np
from scipy.linalg import expm
from scipy.stats import special_ortho_group
def skew(X): return 0.5*(X-X.T)
def gradV(U):
    M=U.T@(U**3); return -U@skew(M)
def dmax(U): return np.max(np.abs(np.angle(np.linalg.eigvals(U))))
rng=np.random.default_rng(7)
def rand_Omega(theta_max, mode):
    Q=special_ortho_group.rvs(6,random_state=rng.integers(1e9))
    if mode=='equal': angs=[theta_max]*3
    else: angs=[theta_max, rng.uniform(0,theta_max), rng.uniform(0,theta_max)]
    B=np.zeros((6,6))
    for k,a in enumerate(angs):
        B[2*k,2*k+1]=-a; B[2*k+1,2*k]=a
    return Q@B@Q.T
dt=0.01; T=6.0
fails=0; viol=0; worst_ratio=0; n=0
for mode in ['equal','random']:
    for th0 in [np.radians(30),np.radians(40),np.radians(44)]:
        for tr in range(150):
            U=expm(rand_Omega(th0,mode)); d0=dmax(U)
            t=0.0; ok=True
            while t<T:
                # RK-like small step on manifold
                U=U@expm(-dt*(U.T@gradV(U))); t+=dt
                if abs(t-round(t))<1e-9:
                    bound=np.exp(-t)*np.tan(2*d0)
                    r=np.tan(2*min(dmax(U),np.pi/4-1e-12))/bound
                    worst_ratio=max(worst_ratio,r)
                    if r>1+1e-6: ok=False
            for _ in range(3000):
                G=gradV(U); U=U@expm(-0.3*(U.T@G))
                if np.linalg.norm(G)<1e-12: break
            n+=1
            if not np.allclose(U,np.eye(6),atol=1e-6): fails+=1
            if not ok: viol+=1
print(f"trials={n}, did not return to I: {fails}, violated tan(2 dmax(t)) <= e^(-mu t) tan(2 dmax0): {viol}, worst ratio={worst_ratio:.4f}")
