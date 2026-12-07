# Independent toy check of Theorem 6.9 (Omega(1/|beta|) CRN finite-difference variance) vs score-covariance (6.22).
import numpy as np
rng = np.random.default_rng(1)
T = 0.35; dt = 0.01
def gradx(x, th): return 4*x*(x*x-1) + th          # E = (x^2-1)^2 + th*x ; dE/dth = x ; L(x)=x
P = 20000                                           # independent chain pairs
# exact finite-T gradient: d/dth E[x] = -(1/T) Var(x) at th=0 (L = x, dE/dth = x)
xs = np.linspace(-3,3,200001); w = np.exp(-((xs**2-1)**2)/T); w/=w.sum()
true = -(np.sum(w*xs**2)-np.sum(w*xs)**2)/T
print(f"true grad = {true:.5f}")
# equilibrium initial conditions from a long burn-in at th=0
x0 = rng.choice(xs, size=P, p=w)
Tsim = 60.0; nsteps = int(Tsim/dt)
for beta in [0.08, 0.04, 0.02, 0.01, 0.005]:
    xp = x0.copy(); xm = x0.copy()
    for s in range(nsteps):
        xi = rng.standard_normal(P)*np.sqrt(2*T*dt)       # common random numbers
        xp += -gradx(xp, +beta)*dt + xi                    # E + beta*L
        xm += -gradx(xm, -beta)*dt + xi                    # E - beta*L
    g = (xp - xm)/(2*beta)
    split = np.mean(np.sign(xp) != np.sign(xm))
    print(f"beta={beta:6.3f}: CRN-FD mean={g.mean():8.4f}  per-pair Var={g.var():10.2f}  Var*|beta|={g.var()*beta:7.4f}  split prob={split:.4f} split/|beta|={split/beta:.3f}")
# score-covariance single-phase estimator from the beta=0 chain samples (per-sample variance)
x = x0.copy()
for s in range(nsteps):
    x += -gradx(x, 0.0)*dt + rng.standard_normal(P)*np.sqrt(2*T*dt)
Lc = x - x.mean()
gs = -(Lc*x)/T                    # per-sample contribution to -(1/T)Cov(L, dE/dth)
print(f"score-cov: mean={gs.mean():.4f}  per-sample Var={gs.var():.3f}  (independent of beta)")
