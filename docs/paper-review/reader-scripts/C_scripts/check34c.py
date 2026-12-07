import numpy as np
from scipy.linalg import expm
def skew(X): return 0.5*(X-X.T)
def sym(X): return 0.5*(X+X.T)
def gradV(U, mu=1.0):
    M=U.T@(U**3); return -mu*U@skew(M)
def rho(perm):
    P=np.zeros((6,6))
    for i,j in enumerate(perm): P[j,i]=1
    p=list(perm); s=1; seen=[False]*5
    for i in range(5):
        if not seen[i]:
            l=0; j=i
            while not seen[j]:
                seen[j]=True; j=p[j]; l+=1
            if l%2==0: s=-s
    P[5,5]=s
    return P
C5=rho((1,2,3,4,0))
def flow(U0, gradfun, eta=0.05, steps=40000, tol=1e-12):
    U=U0.copy()
    for t in range(steps):
        G=gradfun(U)
        U=U@expm(-eta*(U.T@G))
        if np.linalg.norm(G)<tol: break
    return U
cU=1.1
def grad_anchor(U, muU):
    M=U.T; W=cU*np.eye(6)+sym(M)
    return -(muU/2)*U@skew(M@np.linalg.inv(W))
lo,hi=0.6,0.8
for it in range(10):
    mid=(lo+hi)/2
    U=flow(C5, lambda U: gradV(U)+grad_anchor(U,mid))
    if np.linalg.norm(U-np.eye(6))<1e-3: hi=mid
    else: lo=mid
print("log-det anchor (cU=1.1) erasure threshold muU/mu in", lo, hi)
U=flow(C5, lambda U: gradV(U)+grad_anchor(U,0.40))
print("bias at muU/mu=0.40:", np.linalg.norm(U-C5))
