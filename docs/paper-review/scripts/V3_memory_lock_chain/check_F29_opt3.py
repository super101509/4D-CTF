"""Bounded adversarial optimisation of the Toy-B violation with analytic gradients and Newton polishing."""
import numpy as np
from scipy.optimize import minimize
eps = np.array([1., -1., -1., 1.])
def rbound(lam, r0, F=1.0):
    rts = np.roots([lam, 0, -lam*r0**2, -F]); return float(max(rts[np.abs(rts.imag) < 1e-9].real))
def EG(z, lam, r0, c2w, wc, fA, fB):
    E = 0.0; G = np.zeros_like(z)
    for off, f in [(0, fA), (6, fB)]:
        x = z[off:off+4]; p0 = z[off+4]; p1 = z[off+5]
        m = 0.25*np.sum(eps*x)
        E += np.sum(0.25*lam*(x**2-r0**2)**2 - f*x) + 0.25*lam*(p0**2-r0**2)**2
        E += 0.5*c2w*0.25*np.sum((p0-x)**2) + 0.5*c2w*(p1-m)**2
        G[off:off+4] += lam*x*(x**2-r0**2) - f - c2w*0.25*(p0-x) - c2w*(p1-m)*0.25*eps
        G[off+4] += lam*p0*(p0**2-r0**2) + c2w*0.25*np.sum(p0-x)
        G[off+5] += c2w*(p1-m)
    E += 0.5*c2w*wc*((z[4]-z[10])**2 + (z[5]-z[11])**2)
    G[4] += c2w*wc*(z[4]-z[10]); G[10] -= c2w*wc*(z[4]-z[10])
    G[5] += c2w*wc*(z[5]-z[11]); G[11] -= c2w*wc*(z[5]-z[11])
    return E, G
def solve(prm, fA, fB):
    lam, r0, c2w, wc = prm
    rb = rbound(lam, r0)
    z0 = np.concatenate([rb*np.sign(fA), [0.5, 0.0], rb*np.sign(fB), [0.5, 0.0]])
    res = minimize(EG, z0, args=(lam, r0, c2w, wc, fA, fB), jac=True, method='L-BFGS-B', options={'gtol': 1e-13, 'ftol': 1e-15, 'maxiter': 50000})
    z = res.x
    gn = np.linalg.norm(EG(z, lam, r0, c2w, wc, fA, fB)[1])
    ch = np.concatenate([z[:4], z[6:10]])
    return np.max(np.abs(ch))/rb, z, gn
fA = np.array([1., 1., -1., 1.]); fB = np.array([-1., 1., 1., -1.])
lo = np.log([0.1, 0.3, 0.1, 0.1]); hi = np.log([500, 3, 500, 1000])
def obj(p):
    p = np.clip(p, lo, hi)
    ratio, z, gn = solve(np.exp(p), fA, fB)
    return -ratio if gn < 1e-6 else 0.0
best = None
rng = np.random.default_rng(3)
for k in range(12):
    p0 = rng.uniform(lo, hi)
    r = minimize(obj, p0, method='Nelder-Mead', options={'maxiter': 300, 'xatol': 1e-4, 'fatol': 1e-8})
    if best is None or r.fun < best.fun: best = r
prm = np.exp(np.clip(best.x, lo, hi))
ratio, z, gn = solve(prm, fA, fB)
lam, r0, c2w, wc = prm
# Hessian by FD of analytic gradient
n = len(z); H = np.zeros((n, n)); h = 1e-6
for i in range(n):
    e = np.zeros(n); e[i] = h
    H[:, i] = (EG(z+e, *prm, fA, fB)[1] - EG(z-e, *prm, fA, fB)[1])/(2*h)
print(f"best params lam={lam:.3f}, r0={r0:.3f}, c2*w={c2w:.3f}, w_coarse={wc:.3f}")
print(f"max|phi|/r_bound = {ratio:.4f}; |grad| = {gn:.1e}; min Hessian eig = {np.min(np.linalg.eigvalsh(0.5*(H+H.T))):.4f}")
print("children A:", np.round(z[:4], 4), " B:", np.round(z[6:10], 4), " r_bound:", round(rbound(lam, r0), 4))
