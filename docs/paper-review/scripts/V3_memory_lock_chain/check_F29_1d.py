"""Fast 1-D (collinear) version of toy A/B for the Theorem 5.14(iv) max principle.
All fields along e1; transports = I; children are boundary vertices with E_mc force f_c = +-F_max.
Haar signs eps = (+1,-1,-1,+1). Equilibria solved with fsolve; stability checked via Hessian."""
import numpy as np
from scipy.optimize import fsolve, minimize

lam, r0, c2, w, F = 1.0, 1.0, 1.0, 1.0, 1.0
rb = max(np.roots([lam, 0, -lam*r0**2, -F]).real)  # real root
eps = np.array([1., -1., -1., 1.])

def E_A(z, f, alpha1, wh=0.0):
    x = z[:4]; p0, p1 = z[4], z[5]
    m = 0.25*np.sum(eps*x)
    E = np.sum(0.25*lam*(x**2-r0**2)**2 - f*x)
    E += 0.5*c2*wh*((x[0]-x[1])**2 + (x[0]-x[2])**2 + (x[1]-x[3])**2 + (x[2]-x[3])**2)
    E += 0.25*lam*(p0**2-r0**2)**2 + 0.5*alpha1*(p0**2 + p1**2)
    E += 0.5*c2*(w/4)*np.sum((p0-x)**2) + 0.5*c2*w*(p1-m)**2
    return E

def num_grad(fun, z, h=1e-7):
    g = np.zeros_like(z)
    for i in range(len(z)):
        e = np.zeros_like(z); e[i] = h
        g[i] = (fun(z+e)-fun(z-e))/(2*h)
    return g

def num_hess(fun, z, h=1e-5):
    n = len(z); H = np.zeros((n, n))
    for i in range(n):
        e = np.zeros(n); e[i] = h
        H[:, i] = (num_grad(fun, z+e) - num_grad(fun, z-e))/(2*h)
    return 0.5*(H+H.T)

print(f"r_bound = {rb:.6f}")
f = F*np.array([1., 1., 1., -1.])     # children 1,2,3 pushed along +e1, child 4 (eps=+1) along -e1
for alpha1 in [0.0, 1.0, 5.0, 50.0, 1e4]:
    for wh in [0.0, 0.02]:
        fun = lambda z: E_A(z, f, alpha1, wh)
        z0 = np.array([rb, rb, rb, -rb, 0.5, 0.0])
        res = minimize(fun, z0, method='BFGS', options={'gtol': 1e-13})
        z = res.x
        g = num_grad(fun, z); H = num_hess(fun, z)
        m = 0.25*np.sum(eps*z[:4]); r1 = z[5]-m
        rmax = np.max(np.abs(z[:4]))
        print(f"alpha1={alpha1:>7}, wh={wh}: x={np.round(z[:4],5)}, p0={z[4]:.4f}, p1={z[5]:.4f}, "
              f"r_P1={r1:+.4f}, |grad|={np.linalg.norm(g):.1e}, minEigHess={np.min(np.linalg.eigvalsh(H)):.3f}, "
              f"max|phi|/r_bound={rmax/rb:.4f}")

# Toy B: alpha=0 everywhere; P and P' Slot-1 heads joined by coarse horizontal link w_c.
def E_B(z, fA, fB, wc, wh=0.0):
    zA = z[:6]; zB = z[6:]
    E = E_A(zA, fA, 0.0, wh) + E_A(zB, fB, 0.0, wh)
    E += 0.5*c2*wc*((zA[4]-zB[4])**2 + (zA[5]-zB[5])**2)
    return E
fA = F*np.array([1., 1., 1., -1.])
fB = F*np.array([-1., -1., -1., 1.]) * 0 + F*np.array([1., -1., -1., 1.])  # block B: wavelet mean opposite sign
for wc in [0.5, 2.0, 10.0, 100.0]:
    fun = lambda z: E_B(z, fA, fB, wc)
    z0 = np.array([rb, rb, rb, -rb, 0.5, 0.0, rb, -rb, -rb, rb, 0.0, 0.0])
    res = minimize(fun, z0, method='BFGS', options={'gtol': 1e-13})
    z = res.x; g = num_grad(fun, z); H = num_hess(fun, z)
    mA = 0.25*np.sum(eps*z[:4]); rA = z[5]-mA
    rmax = np.max(np.abs(np.concatenate([z[:4], z[6:10]])))
    print(f"Toy B wc={wc:>6}: xA={np.round(z[:4],4)}, xB={np.round(z[6:10],4)}, r_P1(A)={rA:+.4f}, "
          f"|grad|={np.linalg.norm(g):.1e}, minEigHess={np.min(np.linalg.eigvalsh(H)):.3f}, max|phi|/r_bound={rmax/rb:.4f}")
