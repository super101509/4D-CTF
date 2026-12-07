import sympy as sp, numpy as np
# (i) barrier height
lam, lmin, r = sp.symbols('lambda lambda_min r', positive=True)
V = lam/4*(r**2-1)**2 + sp.Rational(1,2)*lmin*r**2
rstar2 = sp.solve(sp.diff(V, r)/r, r**2) if False else [1 - lmin/lam]
Vstar = sp.simplify(V.subs(r, sp.sqrt(1 - lmin/lam)))
print("Delta E_blur =", sp.factor(sp.simplify(V.subs(r,0) - Vstar)))
# (ii) Fokker-Planck invariance of Gibbs under gyroscopic G, 2D phi, 2D v
x1,x2,v1,v2,T,m1,m2,g1,g2,k = sp.symbols('x1 x2 v1 v2 T m1 m2 g1 g2 k', positive=True)
E = lam/4*(x1**2+x2**2-1)**2 + sp.Rational(1,3)*x1 + x1*x2**2/7   # arbitrary smooth potential
M = sp.diag(m1, m2); Gm = sp.Matrix([[0,k],[-k,0]]); Gam = sp.diag(g1, g2)
v = sp.Matrix([v1, v2]); x = sp.Matrix([x1, x2])
H = (v.T*M*v)[0]/2 + E
pi = sp.exp(-H/T)
gradE = sp.Matrix([sp.diff(E, x1), sp.diff(E, x2)])
drift_x = v
drift_v = M.inv()*(-gradE - Gam*v + Gm*v)
D_v = M.inv()*(T*Gam)*M.inv()     # diffusion (1/2 sigma sigma^T) for dv with M dv = ... + sqrt(2 T Gamma) dW
flux = 0
for i in range(2):
    flux += -sp.diff(drift_x[i]*pi, x[i]) - sp.diff(drift_v[i]*pi, v[i])
    for j in range(2):
        flux += sp.diff(D_v[i,j]*pi, v[i], v[j])
print("Fokker-Planck L* pi simplifies to:", sp.simplify(flux/pi))
# coupled Hessian at phi=0 on a 2D grid: -lam I + c2 * Laplacian (A=0, U=I, w=1)
def lap(L):
    n=L*L; Lm=np.zeros((n,n))
    for a in range(L):
        for b in range(L):
            i=a*L+b
            for da,db in ((1,0),(0,1)):
                if a+da<L and b+db<L:
                    j=(a+da)*L+(b+db); Lm[i,i]+=1; Lm[j,j]+=1; Lm[i,j]-=1; Lm[j,i]-=1
    return Lm
Lg = lap(15)
for c2 in [3.0, 1.0, 0.4, 0.1]:
    ev = np.linalg.eigvalsh(-4.0*np.eye(225) + c2*Lg)
    print(f"c2={c2}: Hessian eigenvalues at phi=0 in [{ev.min():.3f}, {ev.max():.3f}] -> {'saddle' if ev.max()>0 else 'maximum'}")
