import numpy as np
from scipy.linalg import expm, eigvals
from scipy.integrate import solve_ivp
def skew(X): return 0.5*(X-X.T)
def sym(X): return 0.5*(X+X.T)
rng=np.random.default_rng(5)
# ---- Prop 3.16 / Thm 3.17 Part A
for tr in range(5):
    m,gam,Om2,B=rng.uniform(0.2,3),rng.uniform(0.1,2),rng.uniform(0.01,2),rng.uniform(-5,5)
    r=np.roots([m,B+1j*gam,-Om2]); 
    s=np.sqrt((B+1j*gam)**2+4*m*Om2); u,v=s.real,s.imag
    if u<0: u,v=-u,-v
    al=v**2/gam**2
    print(f"Im(roots)={np.round(r.imag,4)} (<=0) | Gslow={-max(r.imag):.6f} vs gam(1-sqrt(al))/(2m)={gam*(1-np.sqrt(al))/(2*m):.6f} | B^2={B**2:.6f} vs formula={al*(4*m*Om2/(1-al)-gam**2):.6f}")
# group velocity ratio
mc2w=1.0; k=2*np.sqrt(mc2w)
print("ratio at |kappa|=2sqrt(mc2w):", ((np.sqrt(k**2+mc2w)+k)/np.sqrt(mc2w))**2, 9+4*np.sqrt(5))
# numeric v_g from lattice dispersion (gamma=Meff=sigma=0), m=1,c2w=1,kappa=2
m=1; c2w=1; kap=2.0
def wplus(kk):
    Bk=-2*kap*np.sin(kk); O2=4*c2w*np.sin(kk/2)**2
    return (-Bk+np.sqrt(Bk**2+4*m*O2))/(2*m)
h=1e-6
vf=(wplus(2*h)-wplus(h))/h; vb=(wplus(-h)-wplus(-2*h))/h
print("lattice FD v+ / |v-| :", vf/abs(vb))
# ---- Part B 2-mode: spectral gap vs kappa
def gap(kap, m0=1,m1=1,g0=2.0,g1=0.0125,k0=1.0,k1=1.0,kc=0.0):
    M=np.diag([m0,m1]); G=np.diag([g0,g1]); H=np.array([[k0,-kc],[-kc,k1]]); S=np.array([[0,kap],[-kap,0]])
    Mi=np.linalg.inv(M)
    A=np.block([[np.zeros((2,2)),np.eye(2)],[-Mi@H, Mi@(-G+S)]])
    return -max(eigvals(A).real)
for kc in [0.0,0.3]:
  print("kc=",kc, [ (kp, round(gap(kp,kc=kc),5)) for kp in [0,0.05,0.1,0.2,0.4,0.8,1.6,3.2,6.4]])
print("homog:", [ (kp, round(gap(kp,g0=1.2,g1=1.2),5)) for kp in [0,0.5,1,2,4,8]])
# ---- Thm 3.19 anti-periodic 4-ring, fiber d=4
N=4; d=4
def lap(N,d):
    L=np.zeros((N*d,N*d))
    for i in range(N):
        j=(i+1)%N; Uij=np.eye(d)*(-1 if j==0 else 1)  # twist on last edge
        L[i*d:(i+1)*d,i*d:(i+1)*d]+=np.eye(d); L[j*d:(j+1)*d,j*d:(j+1)*d]+=np.eye(d)
        L[i*d:(i+1)*d,j*d:(j+1)*d]-=Uij; L[j*d:(j+1)*d,i*d:(i+1)*d]-=Uij.T
    return L
L=lap(N,d); ev=np.linalg.eigvalsh(L); print("lam_min=",ev.min(), 2-np.sqrt(2))
lam=2.0; c2=1.0
phi0=rng.standard_normal(N*d)*0.5
def rhs1(t,p): return -c2*L@p
def rhs2(t,p):
    P=p.reshape(N,d); nr=np.sum(P**2,1)[:,None]
    return (-c2*L@p - lam*((nr-1)*P).ravel())
s1=solve_ivp(rhs1,[0,50],phi0,rtol=1e-12,atol=1e-14); s2=solve_ivp(rhs2,[0,50],phi0,rtol=1e-12,atol=1e-14)
D=lambda p: 0.5*p@L@p
print("first-order D(50)=",D(s1.y[:,-1]), " Higgs D(50)=",D(s2.y[:,-1]), " exact D_inf=",0.5*N*ev.min()*(1-c2*ev.min()/lam), 2*np.sqrt(2)-2)
print("site norms:", np.linalg.norm(s2.y[:,-1].reshape(N,d),axis=1), np.sqrt(1-c2*ev.min()/lam))
