"""Toy B robustness: add intra-block horizontal strain (weight wh) among the 4 children of each parent."""
import numpy as np
from scipy.optimize import minimize
eps = np.array([1., -1., -1., 1.]); hedges = [(0, 1), (0, 2), (1, 3), (2, 3)]
def rbound(lam, r0, F=1.0):
    rts = np.roots([lam, 0, -lam*r0**2, -F]); return float(max(rts[np.abs(rts.imag) < 1e-9].real))
def EG(z, lam, r0, c2w, wc, wh, fA, fB):
    E = 0.0; G = np.zeros_like(z)
    for off, f in [(0, fA), (6, fB)]:
        x = z[off:off+4]; p0 = z[off+4]; p1 = z[off+5]; m = 0.25*np.sum(eps*x)
        E += np.sum(0.25*lam*(x**2-r0**2)**2 - f*x) + 0.25*lam*(p0**2-r0**2)**2
        E += 0.5*c2w*0.25*np.sum((p0-x)**2) + 0.5*c2w*(p1-m)**2
        G[off:off+4] += lam*x*(x**2-r0**2) - f - c2w*0.25*(p0-x) - c2w*(p1-m)*0.25*eps
        G[off+4] += lam*p0*(p0**2-r0**2) + c2w*0.25*np.sum(p0-x); G[off+5] += c2w*(p1-m)
        for a, b in hedges:
            E += 0.5*c2w*wh*(x[a]-x[b])**2; G[off+a] += c2w*wh*(x[a]-x[b]); G[off+b] -= c2w*wh*(x[a]-x[b])
    E += 0.5*c2w*wc*((z[4]-z[10])**2 + (z[5]-z[11])**2)
    G[4] += c2w*wc*(z[4]-z[10]); G[10] -= c2w*wc*(z[4]-z[10]); G[5] += c2w*wc*(z[5]-z[11]); G[11] -= c2w*wc*(z[5]-z[11])
    return E, G
lam, r0, c2w, wc = 20.0, 1.217, 20.0, 24.441
fA = np.array([1., 1., -1., 1.]); fB = np.array([-1., 1., 1., -1.]); rb = rbound(lam, r0)
for wh in [0.0, 0.01, 0.05, 0.1]:
    z0 = np.concatenate([rb*fA, [0.5, 0.0], rb*fB, [0.5, 0.0]])
    res = minimize(EG, z0, args=(lam, r0, c2w, wc, wh, fA, fB), jac=True, method='L-BFGS-B', options={'gtol': 1e-13, 'ftol': 1e-16, 'maxiter': 50000})
    z = res.x; gn = np.linalg.norm(EG(z, lam, r0, c2w, wc, wh, fA, fB)[1])
    ch = np.concatenate([z[:4], z[6:10]]); r = np.max(np.abs(ch))
    print(f"wh={wh}: max|phi|/r_bound={r/rb:.4f}, |grad|={gn:.1e}, lam r(r^2-r0^2)/F_max={lam*r*(r*r-r0*r0):.3f}")
