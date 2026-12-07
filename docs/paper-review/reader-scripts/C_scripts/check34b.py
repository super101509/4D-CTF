import numpy as np
from scipy.linalg import expm
import sys
sys.path.insert(0,'.')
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
def grad_trace(U,c):  # E = c*(6 - tr U)
    return U@skew(U.T@(-c*np.eye(6)))
lo,hi=0.090,0.095
for it in range(12):
    mid=(lo+hi)/2
    U=flow(C5, lambda U: gradV(U)+grad_trace(U,4*mid))
    if np.linalg.norm(U-np.eye(6))<1e-3: hi=mid
    else: lo=mid
print("Wilson (Np=4) erasure threshold beta/mu in", lo, hi, " => 4beta/mu in", 4*lo, 4*hi)
cU=1.1
def grad_anchor(U, muU):
    M=U.T; W=cU*np.eye(6)+sym(M)
    return -(muU/2)*U@skew(M@np.linalg.inv(W))
for r in [0.5,0.6,0.8,1.0,1.2,1.5,2.0,3.0]:
    U=flow(C5, lambda U: gradV(U)+grad_anchor(U,r))
    print(f"logdet anchor muU/mu={r}: ||U-C5||={np.linalg.norm(U-C5):.4f} ||U-I||={np.linalg.norm(U-np.eye(6)):.4f}")
