import numpy as np, sympy as sp
from scipy.linalg import expm
# (1) principal symbol / dispersion relation of (3.21)
m, c2w, w, kk, kap = sp.symbols('m c2w omega k kappa_dot_k', real=True)
roots = sp.solve(sp.Eq(-m*w**2 + c2w*kk**2 + kap*w, 0), w)
print('roots of -m w^2 + c^2 w0 |k|^2 + (kappa.k) w = 0 :', [sp.simplify(r) for r in roots])
K = sp.symbols('Knorm', positive=True)
vplus = (K + sp.sqrt(K**2 + 4*m*c2w))/(2*m); vminus = (sp.sqrt(K**2 + 4*m*c2w) - K)/(2*m)
print('v+ * v- =', sp.simplify(vplus*vminus), ' (should be c^2 w0 / m)')
# (2) order of the lattice expansion errors (1D direction, so(3)-valued A, link U_{x,x+a} = exp(a A(x)))
def hat(v):
    return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
A = lambda x: hat([np.sin(x), 0.5*np.cos(2*x), 0.3*x])
dA = lambda x: hat([np.cos(x), -np.sin(2*x), 0.3])
phi = lambda x: np.array([np.cos(x), np.sin(3*x), x**2])
dphi = lambda x: np.array([-np.sin(x), 3*np.cos(3*x), 2*x])
d2phi = lambda x: np.array([-np.cos(x), -9*np.sin(3*x), 2.0])
x0 = 0.37
Dphi = dphi(x0) + A(x0) @ phi(x0)
D2phi = d2phi(x0) + dA(x0) @ phi(x0) + 2*A(x0) @ dphi(x0) + A(x0) @ A(x0) @ phi(x0)   # (d + A)^2 phi
print('a        lap_err (claimed O(a^2))   chiral_err (claimed O(a^2))')
for a in [0.1, 0.05, 0.025, 0.0125]:
    Up = expm(a*A(x0)); Um = expm(-a*A(x0 - a))   # U_{x,x+a}, U_{x,x-a} = U_{x-a,x}^T
    lap = (2*phi(x0) - Up @ phi(x0 + a) - Um @ phi(x0 - a)) / a**2     # should -> -D^2 phi
    chi = (Um @ phi(x0 - a) - Up @ phi(x0 + a)) / (2*a)                # should -> -D phi
    print(f'{a:<8} {np.linalg.norm(lap + D2phi):.3e}                  {np.linalg.norm(chi + Dphi):.3e}')
# (3) sign of the Yang-Mills / current terms in (3.22): Abelian so(2) check of the L2 gradient
x, y = sp.symbols('x y', real=True)
a1, a2 = sp.Function('a1')(x, y), sp.Function('a2')(x, y)
F12 = sp.diff(a2, x) - sp.diff(a1, y)            # F_{12} = d1 A2 - d2 A1
g = sp.symbols('g', positive=True)
dens = F12**2/(2*g**2)                           # (1/2g^2)|F|^2 (scalar normalisation)
from sympy.calculus.euler import euler_equations
eq = euler_equations(dens, [a1, a2], [x, y])
# euler_equations returns dL/da - d/dx dL/da_x - ... = 0, i.e. the L2 gradient dE/da_mu
grad_a2 = sp.simplify(eq[1].lhs)
D_nu_F_nu2 = sp.diff(F12, x)                     # sum_nu d_nu F_{nu 2} = d_1 F_{12}
print('L2-gradient dE/dA_2 =', grad_a2, ';  sum_nu D_nu F_{nu 2} =', D_nu_F_nu2,
      ';  ratio =', sp.simplify(grad_a2 / D_nu_F_nu2))
