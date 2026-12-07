import numpy as np
from scipy.linalg import expm
from scipy.stats import special_ortho_group
def skew(X): return 0.5*(X-X.T)
def sym(X): return 0.5*(X+X.T)
rng=np.random.default_rng(2)
d=6; cU=1.1; muU=2.4
U=special_ortho_group.rvs(d,random_state=3); Ub=special_ortho_group.rvs(d,random_state=4)
def Ean(U,Ub): 
    W=cU*np.eye(d)+sym(U.T@Ub); return -muU/2*np.log(np.linalg.det(W))
M=U.T@Ub; W=cU*np.eye(d)+sym(M); Wi=np.linalg.inv(W)
gU=-muU/2*U@skew(M@Wi); gB=muU/2*Ub@skew(Wi@M)
Om=skew(rng.standard_normal((d,d))); h=1e-5
fdU=(Ean(U@expm(h*Om),Ub)-Ean(U@expm(-h*Om),Ub))/(2*h); print("grad_U check:", np.sum(gU*(U@Om)), fdU)
fdB=(Ean(U,Ub@expm(h*Om))-Ean(U,Ub@expm(-h*Om)))/(2*h); print("grad_Ubase check:", np.sum(gB*(Ub@Om)), fdB)
f=lambda t: Ean(Ub@expm(t*Om),Ub); h=1e-4
print("Hess at Ubase:", (f(h)-2*f(0)+f(-h))/h**2, muU/(2*(cU+1))*np.sum(Om**2))
print("peak torque angle logdet:", np.degrees(np.arccos(-1/cU)))
for dc in [6,16]:
    th=np.linspace(0,np.pi,2000001)
    tau=np.gradient(-np.log(cU+(dc-2+2*np.cos(th))/dc),th)
    print(f"scalar trace barrier peak torque angle d={dc}:", np.degrees(th[np.argmax(tau)]))
# Wilson staple gradient with curved base
beta=1.3
Ue=special_ortho_group.rvs(d,random_state=5); S=special_ortho_group.rvs(d,random_state=6); Hb=special_ortho_group.rvs(d,random_state=7)
E=lambda Ue: beta*(d-np.trace(Ue@S@Hb.T))
g=beta*Ue@skew(S@Hb.T@Ue)
fd=(E(Ue@expm(1e-5*Om))-E(Ue@expm(-1e-5*Om)))/2e-5
print("staple grad check:", np.sum(g*(Ue@Om)), fd)
gwrong=beta*Ue@skew(S@Ue@Hb.T)  # omitting conjugation ordering
print("wrong-ordering grad:", np.sum(gwrong*(Ue@Om)))
# KL gate equilibrium
sig=lambda q: 1/(1+np.exp(-q))
qb=0.7; c2=1.0; Dw=0.8; muw=0.5; strain=1.7
def Eg(q):
    wt=sig(q); wtb=sig(qb)
    return c2/2*Dw*wt*strain + muw*(wt*np.log(wt/wtb)+(1-wt)*np.log((1-wt)/(1-wtb)))
qs=np.linspace(-10,10,400001); qstar=qs[np.argmin(Eg(qs))]
print("gate eq q*:", qstar, qb-c2*Dw/(2*muw)*strain)
