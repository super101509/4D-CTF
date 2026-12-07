import numpy as np
from scipy.linalg import expm, logm
np.set_printoptions(precision=6, suppress=True)

def skew(X): return 0.5*(X-X.T)
def sym(X): return 0.5*(X+X.T)

def Vdisc(U, mu=1.0):
    d=U.shape[0]; return mu/4*(d-np.sum(U**4))
def gradV(U, mu=1.0):
    M=U.T@(U**3); return -mu*U@skew(M)

# rho embedding S5 -> SO(6)
def rho(perm):
    # perm: tuple images of 0..4
    P=np.zeros((6,6))
    for i,j in enumerate(perm): P[j,i]=1
    # sign
    p=list(perm); s=1; seen=[False]*5
    for i in range(5):
        if not seen[i]:
            l=0; j=i
            while not seen[j]:
                seen[j]=True; j=p[j]; l+=1
            if l%2==0: s=-s
    P[5,5]=s
    return P

# ---- 1. transposition saddle second derivatives
a=(np.eye(6)[0]-np.eye(6)[1])/np.sqrt(2); b=np.eye(6)[5]
K=np.outer(a,b)-np.outer(b,a)
P12=rho((1,0,2,3,4))
print("exp(pi K)==rho((12)):", np.allclose(expm(np.pi*K),P12))
h=1e-4
def EYM(U,beta=1.0,Np=4): return beta*Np*(6-np.trace(U))
f=lambda th: EYM(expm(th*K))
print("d2 EYM/dth2 at pi (beta=1):", (f(np.pi+h)-2*f(np.pi)+f(np.pi-h))/h**2)
g=lambda th: Vdisc(expm(th*K))
print("d2 Vdisc/dth2 at pi (mu=1):", (g(np.pi+h)-2*g(np.pi)+g(np.pi-h))/h**2)

# ---- 2. C5 eigenangles and skew norm
C5=rho((1,2,3,4,0))
ev=np.linalg.eigvals(C5); print("C5 eigenangles(deg):", np.sort(np.degrees(np.angle(ev))))
print("||skew(C5)||_F:", np.linalg.norm(skew(C5)), np.sqrt(2.5))

# ---- C5 erasure under Wilson (Np=4 plaquettes, neighbours at I) by RGD
def flow(U0, gradfun, eta=0.02, steps=60000, tol=1e-13):
    U=U0.copy()
    for t in range(steps):
        G=gradfun(U)
        Om=U.T@G  # skew
        U=U@expm(-eta*Om)
        if np.linalg.norm(G)<tol: break
    return U
def grad_EYM(U,beta,Np=4):
    # E = beta*Np*(6 - tr U); euclid grad = -beta*Np*I ; riem grad = U skew(U^T egrad)
    return U@skew(U.T@(-beta*Np*np.eye(6)))
for r in [0.05,0.06,0.07,0.08,0.09,0.095,0.10,0.11,0.12]:
    U=flow(C5, lambda U: gradV(U,1.0)+grad_EYM(U,r))
    print(f"beta/mu={r:.3f}: ||U-C5||={np.linalg.norm(U-C5):.4f}  ||U-I||={np.linalg.norm(U-np.eye(6)):.4f}")
# anchor
cU=1.1
def grad_anchor(U, muU, Ubase=np.eye(6)):
    M=U.T@Ubase; W=cU*np.eye(6)+sym(M)
    return -(muU/2)*U@skew(M@np.linalg.inv(W))
for r in [0.30,0.35,0.38,0.39,0.40,0.41,0.45]:
    U=flow(C5, lambda U: gradV(U,1.0)+grad_anchor(U,r))
    print(f"muU/mu={r:.3f}: ||U-C5||={np.linalg.norm(U-C5):.4f}  ||U-I||={np.linalg.norm(U-np.eye(6)):.4f}")
