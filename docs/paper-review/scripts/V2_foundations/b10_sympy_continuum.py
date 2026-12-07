# B10 check 1: exact variational derivative of the continuum Yang-Mills-Higgs energy
#   E[A,phi] = (1/(4 g^2)) * sum_{mu,nu} ||F_{mu nu}||_F^2 + (kappa/2) * sum_mu ||D_mu phi||^2
# with the paper's conventions (Thm 3.9): A_mu in so(3) (real antisymmetric), D_mu = d_mu + A_mu,
# F_{mu nu} = d_mu A_nu - d_nu A_mu + [A_mu, A_nu], Frobenius metric <X,Y> = tr(X^T Y).
# Compare the exact L2 gradient with the bracket printed in eq. (3.22).
import sympy as sp
from sympy.calculus.euler import euler_equations

x = sp.symbols('x1:4', real=True)
g, kappa = sp.symbols('g kappa', positive=True)

# so(3) basis T_a (T_a)_{bc} = -eps_{abc}
def T(a):
    M = sp.zeros(3, 3)
    for b in range(3):
        for c in range(3):
            M[b, c] = -sp.LeviCivita(a, b, c)
    return M
Tb = [T(a) for a in range(3)]

# component functions
Af = [[sp.Function(f'A{mu}{a}')(*x) for a in range(3)] for mu in range(3)]
pf = [sp.Function(f'p{b}')(*x) for b in range(3)]
A = [sum((Af[mu][a] * Tb[a] for a in range(3)), sp.zeros(3, 3)) for mu in range(3)]
phi = sp.Matrix(pf)

def d(M, mu):
    return M.applyfunc(lambda e: sp.diff(e, x[mu]))

F = [[d(A[nu], mu) - d(A[mu], nu) + A[mu] * A[nu] - A[nu] * A[mu] for nu in range(3)] for mu in range(3)]
Dphi = [d(phi, mu) + A[mu] * phi for mu in range(3)]

def frob2(M):
    return sum(e**2 for e in M)

Lag = sp.Rational(1, 4) / g**2 * sum(frob2(F[mu][nu]) for mu in range(3) for nu in range(3)) \
    + kappa / 2 * sum(frob2(Dphi[mu]) for mu in range(3))

funcs = [Af[mu][a] for mu in range(3) for a in range(3)]
eqs = euler_equations(Lag, funcs, x)
# euler_equations returns Eq(dL/df - sum d/dx dL/df_x + ..., 0); the LHS is exactly the L2 functional derivative dE/dA^a_mu
EL = {}
for (mu, a), eq in zip([(mu, a) for mu in range(3) for a in range(3)], eqs):
    EL[(mu, a)] = eq.lhs

# Formulas
def Dadj(X, mu):  # covariant derivative in adjoint rep
    return d(X, mu) + A[mu] * X - X * A[mu]
YMdiv = [sum((Dadj(F[nu][mu], nu) for nu in range(3)), sp.zeros(3, 3)) for mu in range(3)]  # sum_nu D_nu F_{nu mu}
Jcur = [(Dphi[mu] * phi.T - phi * Dphi[mu].T) for mu in range(3)]                         # (D phi) phi^T - phi (D phi)^T

Gcorrect = [-YMdiv[mu] / g**2 + kappa / 2 * Jcur[mu] for mu in range(3)]                  # claimed L2 gradient
Ppaper = [YMdiv[mu] / g**2 + kappa * (phi * Dphi[mu].T - Dphi[mu] * phi.T) for mu in range(3)]  # bracket of (3.22) with c^2 w0 = kappa

# component of a matrix X along T_a w.r.t. the coordinate A^a: dE/dA^a = <T_a, grad> = tr(T_a^T grad)
def comp(X, a):
    return (Tb[a].T * X).trace()

# substitute concrete smooth test functions and evaluate at a random point (exact rationals)
import random
random.seed(1)
subsd = {}
tf = {}
for mu in range(3):
    for a in range(3):
        c = [sp.Rational(random.randint(-9, 9), 7) for _ in range(4)]
        tf[Af[mu][a]] = c[0] * sp.sin(x[0] + 2 * x[1]) + c[1] * sp.cos(x[1] - x[2]) + c[2] * x[0] * x[2] + c[3]
for b in range(3):
    c = [sp.Rational(random.randint(-9, 9), 5) for _ in range(3)]
    tf[pf[b]] = c[0] * sp.cos(x[0] + x[2]) + c[1] * x[1] ** 2 + c[2]
pt = {x[0]: sp.Rational(3, 10), x[1]: sp.Rational(-7, 10), x[2]: sp.Rational(11, 10)}
vals = {g: sp.Rational(3, 2), kappa: sp.Rational(5, 3)}

def ev(expr):
    e = expr.subs(tf).doit()
    e = e.subs(pt).subs(vals)
    return sp.N(e, 30)

print('mu a | exact dE/dA (EL) | <T_a, G_claimed> | <T_a, paper bracket P>')
maxdiff_G = 0
ratios = []
for mu in range(3):
    for a in range(3):
        el = ev(EL[(mu, a)])
        gc = ev(comp(Gcorrect[mu], a))
        pp = ev(comp(Ppaper[mu], a))
        maxdiff_G = max(maxdiff_G, abs(el - gc))
        print(mu, a, sp.N(el, 12), sp.N(gc, 12), sp.N(pp, 12))
print('max |EL - G_claimed| =', sp.N(maxdiff_G, 5))

# separate YM-only and matter-only pieces: paper YM piece vs exact YM gradient
print('\nYM piece only (kappa=0):')
for mu in range(3):
    for a in range(3):
        el = ev(EL[(mu, a)].subs(kappa, 0))
        py = ev(comp(YMdiv[mu] / g**2, a))
        print(mu, a, 'exact grad', sp.N(el, 12), ' paper YM term', sp.N(py, 12), ' ratio', sp.N(py / el, 8) if el != 0 else None)
