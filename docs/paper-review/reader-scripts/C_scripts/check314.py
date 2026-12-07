import numpy as np
from scipy.optimize import brentq
th=np.linspace(-np.pi/8,np.pi/8,4001)[None,:]
psis=np.linspace(0,2*np.pi,721)[:,None]
maxroots=0; worst=None
for eps in np.concatenate([np.linspace(0.01,0.49,50),[0.495,0.499,0.4999]]):
    g=0.5*np.sin(4*th)-eps*np.sin(psis-th)
    nr=np.sum(np.sign(g[:,1:])!=np.sign(g[:,:-1]),axis=1)
    if nr.max()>maxroots: maxroots=nr.max(); worst=(eps,psis[np.argmax(nr),0])
print("max # roots of dE/dtheta in (-pi/8,pi/8), eps<1/2, all psi:", maxroots, worst)
# check that inside (-pi/4,pi/4) there is exactly one local min for eps<1/2 (count roots)
t4=np.linspace(-np.pi/4+1e-6,np.pi/4-1e-6,8001)[None,:]
mx=0
for eps in [0.1,0.3,0.45,0.49,0.499]:
    g=0.5*np.sin(4*t4)-eps*np.sin(psis-t4)
    nr=np.sum(np.sign(g[:,1:])!=np.sign(g[:,:-1]),axis=1)
    print(f"eps={eps}: #roots in (-pi/4,pi/4): min {nr.min()} max {nr.max()}")
def escapes(eps,psi):
    t=np.linspace(-np.pi/4,np.pi/4,20001)
    g=0.5*np.sin(4*t)-eps*np.sin(psi-t)
    return not np.any(np.sign(g[1:])!=np.sign(g[:-1]))
for eps in [0.499,0.5005,0.501,0.51,0.55]:
    esc=[psi for psi in np.linspace(0,2*np.pi,3601) if escapes(eps,psi)]
    print(f"eps={eps}: escaping psi count={len(esc)}", (round(np.degrees(min(esc)),2),round(np.degrees(max(esc)),2)) if esc else "")
psi=5*np.pi/8
f=lambda t,eps: 0.5*np.sin(4*t)-eps*np.sin(psi-t)
r=brentq(lambda t: f(t,0.499), 0.0, np.pi/8); print("theta_eq(0.499, psi=5pi/8) deg =",np.degrees(r))
r2=brentq(lambda t: f(t,0.501), np.pi/2, np.pi/2+np.pi/8); print("theta_eq(0.501) deg =",np.degrees(r2))
s=1/np.sqrt(6); print("eps_perp=",2*s-4*s**3, 2*np.sqrt(6)/9)
for eps in [0.5440,0.5446]:
    print(eps, "escapes at psi=pi/2:", escapes(eps,np.pi/2))
