import numpy as np
from scipy.linalg import expm
from scipy.stats import special_ortho_group
np.set_printoptions(precision=5, suppress=True, linewidth=150)
def skew(X): return 0.5*(X-X.T)
def sym(X): return 0.5*(X+X.T)
def V(U,mu=1.0): return mu/4*(U.shape[0]-np.sum(U**4))
def gradV(U,mu=1.0):
    M=U.T@(U**3); return -mu*U@skew(M)
def hessq(U,Om,mu=1.0):
    M=U.T@(U**3)
    return mu*(np.trace(Om.T@sym(M)@Om)-3*np.sum(U**2*(U@Om)**2))
def basis(d):
    B=[]
    for p in range(d):
        for q in range(p+1,d):
            E=np.zeros((d,d)); E[p,q]=1/np.sqrt(2); E[q,p]=-1/np.sqrt(2); B.append(E)
    return B
def hessmat(U,mu=1.0):
    d=U.shape[0]; B=basis(d); n=len(B); H=np.zeros((n,n))
    for i in range(n):
        H[i,i]=hessq(U,B[i],mu)
    for i in range(n):
        for j in range(i+1,n):
            H[i,j]=H[j,i]=0.5*(hessq(U,B[i]+B[j],mu)-H[i,i]-H[j,j])
    return H
rng=np.random.default_rng(0)
# FD check of hess formula at random U
d=6; U=special_ortho_group.rvs(d,random_state=1)
Om=skew(rng.standard_normal((d,d)))
h=1e-4
f=lambda t: V(U@expm(t*Om))
fd=(f(h)-2*f(0)+f(-h))/h**2
print("Hess formula vs FD:", hessq(U,Om), fd)
# grad FD
fd1=(f(h)-f(-h))/(2*h); print("grad check:", np.sum(gradV(U)*(U@Om)), fd1)
# Hess at identity
H=hessmat(np.eye(6)); print("Hess at I eig range:", np.linalg.eigvalsh(H).min(), np.linalg.eigvalsh(H).max())
# Householder family
for d in [4,5,6,7,8,10,12,16]:
    one=np.ones(d)
    Ud=np.diag([-1]+[1]*(d-1))@(np.eye(d)-2/d*np.outer(one,one))
    g=np.linalg.norm(gradV(Ud))
    H=hessmat(Ud); ev=np.linalg.eigvalsh(H)
    M=Ud.T@(Ud**3); S4=np.sum(Ud**4)
    trform=(d+2)/2*S4-1.5*d
    print(f"d={d}: det={np.linalg.det(Ud):+.0f} |grad|={g:.2e} #neg={np.sum(ev<-1e-9)} #zero={np.sum(abs(ev)<1e-9)} #pos={np.sum(ev>1e-9)} lam_min={ev.min():.5f} trace={np.trace(H):.5f} formula={trform:.5f} H12diag={H[0,0]:.5f} Hdiag_range=({np.diag(H).min():.4f},{np.diag(H).max():.4f})")
