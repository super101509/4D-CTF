# 4-mode S^1 target: modes at angles 0, 90, 180, 270 deg (symmetric). "Blur" = output far from the unit circle.
import numpy as np
rng=np.random.default_rng(0)
modes=np.array([[1,0],[0,1],[-1,0],[0,-1]],float)
y=modes[rng.integers(0,4,size=6000)]+0.05*rng.normal(size=(6000,2))
# (a) MSE-optimal deterministic predictor = conditional mean
mean=y.mean(axis=0); print("MSE predictor output:",np.round(mean,3)," |radius|=",np.linalg.norm(mean).round(3),"-> off-manifold for 100% of queries by construction")
# (b) symmetric quasi-convex energy, e.g. E(y)=||y||^2 or any convex C4-invariant fit: minimizer is 0 -> 100% blur
# (c) non-convex energy that an energy model *can* represent: E(y) = -log sum_m exp(-||y-u_m||^2/(2s^2))
s=0.3
def gradE(Y):
    d=Y[:,None,:]-modes[None,:,:]; w=np.exp(-np.sum(d**2,-1)/(2*s*s)); w/=w.sum(1,keepdims=True)
    return np.einsum('nm,nmd->nd',w,d)/(s*s)
Y=0.05*rng.normal(size=(6000,2))   # start near the blurred origin, like the paper's "6,000 chains from phi=0"
for t in range(400):
    Y=Y-0.01*gradE(Y)+np.sqrt(2*0.01*0.02)*rng.normal(size=Y.shape)   # Langevin, T=0.02
r=np.linalg.norm(Y,axis=1); blur=np.mean(np.abs(r-1)>0.3)
ang=np.mod(np.round(np.degrees(np.arctan2(Y[:,1],Y[:,0]))/90),4).astype(int)
print("non-convex mixture energy + Langevin from origin: blur fraction=",round(float(blur),4)," mode occupancy=",np.bincount(ang,minlength=4)/len(ang))
