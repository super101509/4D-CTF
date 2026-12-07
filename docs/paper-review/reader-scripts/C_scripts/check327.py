import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
def skew(X): return 0.5*(X-X.T)
def gradV(U):
    M=U.T@(U**3); return -U@skew(M)
d=6; iu=np.triu_indices(d,1)
sstar=np.pi/(4*np.sqrt(2))
def Om_of(x):
    X=np.zeros((d,d)); X[iu]=x; X=X-X.T
    return X/np.linalg.norm(X)
def radial(x, s=sstar):
    Oh=Om_of(x); U=expm(s*Oh)
    return np.sum(gradV(U)*(U@Oh))
print("target 1/(2sqrt2)=",1/(2*np.sqrt(2)))
# coordinate plane
x=np.zeros(len(iu[0])); x[0]=1; print("coordinate plane radial:", radial(x))
rng=np.random.default_rng(0)
vals=[radial(rng.standard_normal(15)) for _ in range(10000)]
print("random 10000 min:", min(vals))
best=1e9; bestx=None
for r in range(300):
    x0=rng.standard_normal(15)
    if r%3==0:
        x0=np.zeros(15); x0[rng.integers(15)]=1; x0+=0.3*rng.standard_normal(15)
    res=minimize(radial,x0,method='BFGS',options={'gtol':1e-10,'maxiter':2000})
    if res.fun<best: best=res.fun; bestx=res.x
print("adversarial min radial derivative over sphere s*:", best)
Oh=Om_of(bestx); ev=np.linalg.eigvals(Oh*sstar)
print("principal angles of minimizer (rad):", np.sort(np.abs(np.imag(ev)))[::2])
print("minimizer Omega_hat (rounded):\n", np.round(Oh,3))
