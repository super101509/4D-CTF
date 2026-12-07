import numpy as np
from scipy.linalg import expm
# Path graph (tree => H^1=0, no plaquettes needed), single sector d=3, flat vacuum phi_i=r0 e0, U=I=U_base.
d=3; lam=1.0; alpha=0.5; c2w=1.0; muU=2.4; cU=1.1
r0=np.sqrt(1-alpha/lam); e0=np.eye(d)[0]
basis=[]
for a in range(d):
    for b in range(a+1,d):
        E=np.zeros((d,d)); E[a,b]=1/np.sqrt(2); E[b,a]=-1/np.sqrt(2); basis.append(E)
nb=len(basis)
def num_hess(f,n,h=1e-4):
    H=np.zeros((n,n)); z=np.zeros(n)
    for i in range(n):
        for j in range(i,n):
            ei=np.zeros(n); ej=np.zeros(n); ei[i]=h; ej[j]=h
            v=(f(ei+ej)-f(ei-ej)-f(-ei+ej)+f(-ei-ej))/(4*h*h)
            H[i,j]=H[j,i]=v
    return H
def vert_term(x, pin):
    p=r0*e0+x
    A=alpha*np.eye(d)
    if pin: A=A+np.diag([0,0.3,0.6])   # anisotropic surface frame A_0 at vertex 0 (pins global rotations)
    return lam/4*(p@p-1)**2+0.5*p@A@p
def edge_term(x):
    pi=r0*e0+x[:d]; pj=r0*e0+x[d:2*d]
    Om=sum(x[2*d+k]*basis[k] for k in range(nb)); U=expm(Om)
    r=pi-U@pj; return 0.5*c2w*r@r
def anchor_term(x):
    Om=sum(x[k]*basis[k] for k in range(nb)); U=expm(Om)
    M=U.T@np.eye(d); W=cU*np.eye(d)+0.5*(M+M.T)
    return -0.5*muU*np.log(np.linalg.det(W))
Hv=num_hess(lambda x: vert_term(x,False),d); Hv0=num_hess(lambda x: vert_term(x,True),d)
He=num_hess(edge_term,2*d+nb); Ha=num_hess(anchor_term,nb)
print("anchor per-edge Hessian eigenvalues:",np.round(np.linalg.eigvalsh(Ha),6)," lambda_gauge=",muU/(2*(cU+1)))
for V in [2,4,8,16,32,64]:
    nE=V-1; n=d*V+nb*nE; H=np.zeros((n,n))
    for i in range(V):
        s=slice(d*i,d*i+d); H[s,s]+= Hv0 if i==0 else Hv
    for e in range(nE):
        i,j=e,e+1
        idx=list(range(d*i,d*i+d))+list(range(d*j,d*j+d))+list(range(d*V+nb*e,d*V+nb*e+nb))
        H[np.ix_(idx,idx)]+=He
        ia=list(range(d*V+nb*e,d*V+nb*e+nb)); H[np.ix_(ia,ia)]+=Ha
    ev=np.linalg.eigvalsh(H)
    print(f"V={V:3d}: lambda_min(Hess)={ev[0]:.3e}, next={ev[1]:.3e}")
