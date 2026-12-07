import numpy as np
th=(np.linspace(-np.pi/8,np.pi/8,4000)+1e-7)[None,:]
psis=(np.linspace(0,2*np.pi,720,endpoint=False)+1e-5)[:,None]
maxroots=0; worst=None
for eps in np.concatenate([np.linspace(0.01,0.49,50),[0.495,0.499,0.4999]]):
    g=0.5*np.sin(4*th)-eps*np.sin(psis-th)
    nr=np.sum(np.sign(g[:,1:])!=np.sign(g[:,:-1]),axis=1)
    if nr.max()>maxroots: maxroots=nr.max(); worst=(eps,psis[np.argmax(nr),0])
print("max # roots of dE/dtheta in (-pi/8,pi/8) for eps<1/2 over psi grid:", maxroots, worst)
# local minima count in (-pi/4,pi/4)
t4=(np.linspace(-np.pi/4,np.pi/4,8000)+1e-7)[None,:]
for eps in [0.1,0.3,0.45,0.49,0.499]:
    g=0.5*np.sin(4*t4)-eps*np.sin(psis-t4)
    mins=np.sum((g[:,:-1]<0)&(g[:,1:]>0),axis=1)
    print(f"eps={eps}: #local minima in basin: min {mins.min()} max {mins.max()}")
def escapes(eps,psi):
    t=np.linspace(-np.pi/4,np.pi/4,20000)+1e-7
    g=0.5*np.sin(4*t)-eps*np.sin(psi-t)
    return not np.any(np.sign(g[1:])!=np.sign(g[:-1]))
for eps in [0.5005,0.501]:
    esc=np.array([psi for psi in np.linspace(0,2*np.pi,3600,endpoint=False) if escapes(eps,psi)])
    d=np.degrees(esc); w1=d[d<180]; w2=d[d>180]
    print(f"eps={eps}: windows [{w1.min():.2f},{w1.max():.2f}] and [{w2.min():.2f},{w2.max():.2f}]")
