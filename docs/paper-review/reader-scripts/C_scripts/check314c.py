import numpy as np
from scipy.linalg import expm
def skew(X): return 0.5*(X-X.T)
def gradV(U):
    M=U.T@(U**3); return -U@skew(M)
def flow(U, phi_i, phi_j, k, eta=0.05, steps=6000):
    for t in range(steps):
        G=gradV(U) - k*U@skew(U.T@np.outer(phi_i,phi_j))
        U=U@expm(-eta*(U.T@G))
        if np.linalg.norm(G)<1e-12: break
    return U
def dist_to_I(U): return np.linalg.norm(U-np.eye(6))
rng=np.random.default_rng(3)
eps=0.495; locked=0; maxang=0
for tr in range(300):
    a=rng.standard_normal(6); a/=np.linalg.norm(a)
    b=rng.standard_normal(6); b/=np.linalg.norm(b)
    U=flow(np.eye(6),a,b,eps)   # c^2 w |phi_i||phi_j| / mu = eps
    ok = np.allclose(np.round(U),np.eye(6)) and np.linalg.norm(U-np.eye(6))<1.2
    locked+=ok
    ang=np.max(np.abs(np.angle(np.linalg.eigvals(U)))); maxang=max(maxang,ang)
print(f"random pairs eps={eps}: locked {locked}/300, max principal angle {np.degrees(maxang):.2f} deg")
# adversarial oblique: rotate phi_j by 112.5deg in oblique planes
for eps in [0.49,0.499,0.501]:
    res=[]
    for tr in range(200):
        u=rng.standard_normal(6); u/=np.linalg.norm(u)
        v=rng.standard_normal(6); v-=v@u*u; v/=np.linalg.norm(v)
        if tr==0: u=np.eye(6)[0]; v=np.eye(6)[1]
        psi=5*np.pi/8
        b=u; a=np.cos(psi)*u+np.sin(psi)*v
        U=flow(np.eye(6),a,b,eps)
        res.append(np.max(np.abs(np.angle(np.linalg.eigvals(U)))))
    res=np.degrees(np.array(res))
    print(f"oblique psi=112.5deg eps={eps}: coord-plane final angle {res[0]:.2f}; oblique max {res[1:].max():.2f} deg, #escaped(>45deg) {np.sum(res[1:]>45)}")
