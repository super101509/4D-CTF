import os
import numpy as np
from scipy.optimize import minimize
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'check_F29_scan.py')).read().split("best = (0, None)")[0])   # reuse helper definitions only
lam, r0, c2w, wc = 4.0, 1.0, 2.0, 10.0
F = 1.0
fA = F*np.array([1.0, 1.0, -1.0, 1.0]); fB = F*np.array([-1.0, 1.0, 1.0, -1.0])
block = make(lam, r0, c2w, 1.0); rb = rbound(lam, r0, F)
def E(z):
    return block(z[:4], z[4], z[5], fA) + block(z[6:10], z[10], z[11], fB) + 0.5*c2w*wc*((z[4]-z[10])**2 + (z[5]-z[11])**2)
z0 = np.concatenate([rb*fA, [0.5, 0.0], rb*fB, [0.5, 0.0]])
res = minimize(E, z0, method='BFGS', options={'gtol': 1e-13})
z = res.x; g = ngrad(E, z); H = nhess(E, z)
ch = np.concatenate([z[:4], z[6:10]])
eps = np.array([1., -1., -1., 1.])
rA = z[5] - 0.25*np.sum(eps*z[:4]); rB = z[11] - 0.25*np.sum(eps*z[6:10])
print(f"r_bound={rb:.5f}; children A={np.round(z[:4],5)}, B={np.round(z[6:10],5)}")
print(f"parents: p0A={z[4]:.4f}, p1A={z[5]:.4f}, p0B={z[10]:.4f}, p1B={z[11]:.4f}; Slot-1 residuals rA={rA:+.4f}, rB={rB:+.4f}")
print(f"|grad|={np.linalg.norm(g):.2e}, min Hessian eigenvalue={np.min(np.linalg.eigvalsh(H)):.4f}, max|phi|/r_bound={np.max(np.abs(ch))/rb:.4f}")
# energy-balance at the max child: lam r (r^2-r0^2) vs F_max
i = np.argmax(np.abs(ch)); r = abs(ch[i])
print(f"at max child: lam*r*(r^2-r0^2) = {lam*r*(r*r-r0*r0):.4f}  > F_max = {F}")
