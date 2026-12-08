"""Chapter 8, Section 8.8 (reviews B10, B11): exact symbolic checks of the corrected continuum gauge equation.
Conventions (v1.1 Thm 3.9): A_mu in so(3) real antisymmetric, D_mu = d_mu + A_mu, F_munu = d_mu A_nu - d_nu A_mu + [A_mu, A_nu],
Frobenius metric <X, Y> = tr(X^T Y).  Continuum energy (Definition 8.20)
   E = (1/(4 g^2)) sum_{mu,nu} ||F_munu||^2 + (kappa/2) sum_mu ||D_mu phi||^2 + (m_U^2/2) sum_mu ||A_mu||^2.
(1) Euler-Lagrange derivative of E (jet-variable calculus, exact rational arithmetic, random quadratic polynomial fields,
    non-Abelian so(3), 3 dimensions) == -g^-2 sum_nu D_nu F_numu + (kappa/2) J_mu + m_U^2 A_mu,
    J_mu = (D_mu phi) phi^T - phi (D_mu phi)^T;  exact ratios of the v1.1 (3.22) bracket terms to the true gradient terms.
(2) symbols of the linearised flows: corrected (3.22') vs printed (3.22); the Higgs mass operator A -> (A Pi + Pi A)/2 is PSD.
(3) anchor: ln det(c I + sym(exp(aX))) = d ln(c+1) - a^2 ||X||^2 / (2 (c+1)) + O(a^4) (symbolic and numerical, so(3), so(4)).
(4) scaling algebra on a D-dimensional lattice of spacing a and on pyramid level z (a_z = 2^z a_0).
Run: OMP_NUM_THREADS=1 python3 -I t8_continuum_sympy.py
"""
import random
import numpy as np
import sympy as sp
from scipy.linalg import expm

random.seed(3)
x = sp.symbols('x1:4', real=True)
g, kappa, mU = sp.symbols('g kappa m_U', positive=True)


def Tgen(a):
    M = sp.zeros(3, 3)
    for b in range(3):
        for c in range(3):
            M[b, c] = -sp.LeviCivita(a, b, c)
    return M


Tb = [Tgen(a) for a in range(3)]
comp = lambda X, a: (Tb[a].T * X).trace() / 2          # coordinate w.r.t. T_a (<T_a, T_b> = 2 delta_ab)

# ---------------------------------------------------------------- (1) Euler-Lagrange via jet variables
Av = [[sp.Symbol(f'A_{mu}{a}') for a in range(3)] for mu in range(3)]
dAv = [[[sp.Symbol(f'dA_{nu}{mu}{a}') for a in range(3)] for mu in range(3)] for nu in range(3)]   # d_nu A^a_mu
Pv = [sp.Symbol(f'p_{b}') for b in range(3)]
dPv = [[sp.Symbol(f'dp_{nu}{b}') for b in range(3)] for nu in range(3)]                           # d_nu p_b
lin = lambda coeffs: sum((coeffs[a] * Tb[a] for a in range(3)), sp.zeros(3, 3))
Am = [lin(Av[mu]) for mu in range(3)]
dAm = [[lin(dAv[nu][mu]) for mu in range(3)] for nu in range(3)]                                   # dAm[nu][mu] = d_nu A_mu
phi_j = sp.Matrix(Pv)
F_j = [[dAm[mu][nu] - dAm[nu][mu] + Am[mu] * Am[nu] - Am[nu] * Am[mu] for nu in range(3)] for mu in range(3)]
Dphi_j = [sp.Matrix(dPv[mu]) + Am[mu] * phi_j for mu in range(3)]
frob2 = lambda M: sum(e ** 2 for e in M)
Lag = sp.expand(sp.Rational(1, 4) / g ** 2 * sum(frob2(F_j[m][n]) for m in range(3) for n in range(3))
                + kappa / 2 * sum(frob2(Dphi_j[m]) for m in range(3)) + mU ** 2 / 2 * sum(frob2(Am[m]) for m in range(3)))
jets = ([Av[mu][a] for mu in range(3) for a in range(3)] + [dAv[n][mu][a] for n in range(3) for mu in range(3) for a in range(3)]
        + Pv + [dPv[n][b] for n in range(3) for b in range(3)])

# random quadratic polynomial test fields with rational coefficients
monos = [sp.Integer(1)] + list(x) + [x[i] * x[j] for i in range(3) for j in range(i, 3)]
rpoly = lambda den: sum(sp.Rational(random.randint(-9, 9), den) * m for m in monos)
fA = [[rpoly(7) for a in range(3)] for mu in range(3)]
fP = [rpoly(5) for b in range(3)]
pt = {x[0]: sp.Rational(3, 10), x[1]: sp.Rational(-7, 10), x[2]: sp.Rational(11, 10)}
# values of every jet variable and of its x_nu-derivative at the point
jval, jder = {}, {}
for mu in range(3):
    for a in range(3):
        jval[Av[mu][a]] = fA[mu][a].subs(pt)
        for n in range(3):
            jval[dAv[n][mu][a]] = sp.diff(fA[mu][a], x[n]).subs(pt)
for b in range(3):
    jval[Pv[b]] = fP[b].subs(pt)
    for n in range(3):
        jval[dPv[n][b]] = sp.diff(fP[b], x[n]).subs(pt)
for nu in range(3):
    for mu in range(3):
        for a in range(3):
            jder[(Av[mu][a], nu)] = sp.diff(fA[mu][a], x[nu]).subs(pt)
            for r in range(3):
                jder[(dAv[r][mu][a], nu)] = sp.diff(fA[mu][a], x[r], x[nu]).subs(pt)
    for b in range(3):
        jder[(Pv[b], nu)] = sp.diff(fP[b], x[nu]).subs(pt)
        for r in range(3):
            jder[(dPv[r][b], nu)] = sp.diff(fP[b], x[r], x[nu]).subs(pt)


def total_derivative_at(G, nu):
    """(d/dx_nu) G(jet(x)) at the point, by the chain rule over all jet variables."""
    return sum(sp.diff(G, s).subs(jval) * jder[(s, nu)] for s in jets if G.has(s))


def EL_at(Lfun):
    out = {}
    for mu in range(3):
        for a in range(3):
            val = sp.diff(Lfun, Av[mu][a]).subs(jval)
            for nu in range(3):
                val -= total_derivative_at(sp.diff(Lfun, dAv[nu][mu][a]), nu)
            out[(mu, a)] = sp.expand(val / 2)         # /2: coordinate of the Frobenius gradient w.r.t. T_a (|T_a|^2 = 2)
    return out


# explicit fields: corrected gradient and the printed (3.22) bracket at the point
A_x = [lin(fA[mu]) for mu in range(3)]
phi_x = sp.Matrix(fP)
dx = lambda M, n: M.applyfunc(lambda e: sp.diff(e, x[n]))
F_x = [[dx(A_x[nu], mu) - dx(A_x[mu], nu) + A_x[mu] * A_x[nu] - A_x[nu] * A_x[mu] for nu in range(3)] for mu in range(3)]
YMdiv = [sum((dx(F_x[nu][mu], nu) + A_x[nu] * F_x[nu][mu] - F_x[nu][mu] * A_x[nu] for nu in range(3)), sp.zeros(3, 3))
         for mu in range(3)]
Dphi_x = [dx(phi_x, mu) + A_x[mu] * phi_x for mu in range(3)]
J_x = [Dphi_x[mu] * phi_x.T - phi_x * Dphi_x[mu].T for mu in range(3)]
ev = lambda M: M.applyfunc(lambda e: sp.expand(e).subs(pt))
YMp, Jp, Ap = [ev(M) for M in YMdiv], [ev(M) for M in J_x], [ev(M) for M in A_x]

print("(1) exact L2 gradient of E (jet-variable Euler-Lagrange, so(3), 3D, random quadratic polynomial fields, exact rationals)")
EL_full = EL_at(Lag)
EL_YM = EL_at(Lag.subs({kappa: 0, mU: 0}))
EL_cur = EL_at(Lag.subs({mU: 0}) - Lag.subs({kappa: 0, mU: 0}))
diffs = set()
for mu in range(3):
    for a in range(3):
        target = comp(-YMp[mu] / g ** 2 + kappa / 2 * Jp[mu] + mU ** 2 * Ap[mu], a)
        diffs.add(sp.expand(EL_full[(mu, a)] - target))
print(f"    set over (mu,a) of  dE/dA^a_mu - [-g^-2 sum_nu D_nu F_numu + (kappa/2) J_mu + m_U^2 A_mu]^a  = {diffs}"
      "  (exact, identically in g, kappa, m_U)")
print(f"    sample component (mu,a)=(0,0): dE/dA = {EL_full[(0, 0)]}")
rY, rJ = set(), set()
for mu in range(3):
    for a in range(3):
        rY.add(sp.simplify(comp(YMp[mu] / g ** 2, a) / EL_YM[(mu, a)]))
        rJ.add(sp.simplify(comp(kappa * (phi_x * Dphi_x[mu].T - Dphi_x[mu] * phi_x.T).applyfunc(lambda e: sp.expand(e).subs(pt)), a)
                           / EL_cur[(mu, a)]))
print(f"    (3.22) bracket YM term  g^-2 sum D_nu F_numu      / exact YM gradient term     : {sorted(rY)}")
print(f"    (3.22) bracket current term c^2w0 (phi Dphi^T - Dphi phi^T) / exact current term (c^2 w0 = kappa): {sorted(rJ)}")
print("    => (3.22) dA/dt = -eta[bracket] differs from the gradient flow dA/dt = -eta_A dE/dA by the sign of both terms"
      " and by a factor 2 on the current.")

# ---------------------------------------------------------------- (2) symbols
print("\n(2) linear symbols (Abelian part, A = A_hat e^{i k.x}, 3D)")
k1, k2, k3, eta = sp.symbols('k1 k2 k3 eta', real=True)
kv = sp.Matrix([k1, k2, k3]); k2n = (kv.T * kv)[0]
P_T = sp.eye(3) * k2n - kv * kv.T                     # symbol of -sum_nu d_nu F_numu
S_corr = -eta * (P_T / g ** 2 + mU ** 2 * sp.eye(3))
S_print = eta * P_T / g ** 2
for name, S in [("corrected (3.22')", S_corr), ("printed (3.22), YM part", S_print)]:
    ev_ = S.subs({k1: 1, k2: 2, k3: -2})
    print(f"    {name}: eigenvalues at k=(1,2,-2) (|k|^2 = 9): {sorted([sp.simplify(e) for e in ev_.eigenvals(multiple=True)], key=str)}")
p0 = sp.Matrix([1, 2, 2])
Pi = p0 * p0.T
Mop = sp.zeros(3, 3)
for a in range(3):
    img = (Tb[a] * Pi + Pi * Tb[a]) / 2
    for b in range(3):
        Mop[b, a] = comp(img, b)
print(f"    Higgs mass operator A -> (A Pi + Pi A)/2 at phi0=(1,2,2) (|phi0|^2=9): eigenvalues {sorted(Mop.eigenvals(multiple=True))}"
      "  (>= 0: the corrected current term is dissipative; the printed one, with opposite sign, is anti-dissipative)")

# ---------------------------------------------------------------- (3) anchor expansion
print("\n(3) anchor  -(mu_U/2) ln det(c_U I + sym(e^{aX}))  (U_base = I), sym(e^{aX}) = cosh(aX) = I + a^2 X^2/2 + O(a^4)")
c_, e_ = sp.symbols('c epsilon', positive=True)
rngn = np.random.default_rng(5)
for dim in (3, 4):
    w = sp.symbols(f'w1:{dim*(dim-1)//2+1}', real=True)
    X = sp.zeros(dim, dim); t = 0
    for i in range(dim):
        for j in range(i + 1, dim):
            X[i, j] = w[t]; X[j, i] = -w[t]; t += 1
    p = ((c_ + 1) * sp.eye(dim) + e_ * X ** 2 / 2).det()
    coeff = sp.simplify(sp.diff(p, e_).subs(e_, 0) / p.subs(e_, 0))
    nX2 = sum(v ** 2 for v in X)
    print(f"    so({dim}): [a^2 coefficient of ln det] - ( -||X||^2/(2(c+1)) ) = {sp.simplify(coeff + nX2 / (2 * (c_ + 1)))}")
    Xn = rngn.normal(size=(dim, dim)); Xn = Xn - Xn.T; cU = 1.5
    for aa in (0.2, 0.05, 0.0125):
        U = expm(aa * Xn)
        lhs = np.linalg.slogdet(cU * np.eye(dim) + 0.5 * (U + U.T))[1] - dim * np.log(cU + 1)
        rhs = -aa ** 2 * np.sum(Xn ** 2) / (2 * (cU + 1))
        print(f"        numeric so({dim}), c_U = 1.5, a = {aa:7.4f}: lhs/rhs = {lhs / rhs:.8f}")
print("    => per link E_anchor = const + mu_U a^2 ||A||^2 / (4 (c_U+1)) + O(a^4)")

# ---------------------------------------------------------------- (4) scaling algebra
print("\n(4) scaling algebra: beta ~ a^pb, k = c_lat^2 w0 ~ a^pk, site mass ~ a^pm, eta_U ~ a^pe, mu_U ~ a^pmu")
pb, pk, pm, pe, pmu = sp.symbols('p_beta p_k p_m p_eta p_mu')
conds = [sp.Eq(pm, pk + 2),        # matter: m_site phi'' = k a^2 D^2 phi
         sp.Eq(pe + pb + 2, 0),    # Yang-Mills coefficient in dA/dt: eta_U beta a^2
         sp.Eq(pe + pk, 0),        # current coefficient in dA/dt: eta_U k / 2
         sp.Eq(pe + pmu, 0)]       # anchor mass coefficient in dA/dt: eta_U mu_U / (2 (c_U+1))
sol = sp.solve(conds, [pm, pb, pe, pmu], dict=True)[0]
print(f"    all continuum coefficients a-independent  <=>  {sol}  (one-parameter family in p_k = overall energy normalisation)")
for name, val in [("per-site normalisation, c_lat^2 = c^2/a^2 as in v1.1 Thm 3.9", -2), ("density normalisation k ~ a^(D-2), D = 3", 1)]:
    print(f"    p_k = {val:2d} [{name}]: p_beta = {sol[pb].subs(pk, val)}, p_eta = {sol[pe].subs(pk, val)}, "
          f"p_mu = {sol[pmu].subs(pk, val)}, p_m = {sol[pm].subs(pk, val)}")
print("    v1.1 Thm 3.9 uses p_beta = -1 together with p_k = -2: YM/current ratio ~ a^((p_beta + 2) - p_k) = a^3 -> 0 (review B11)")
z, b0, k0, a0 = sp.symbols('z beta_0 k_0 a_0', positive=True)
ratio = (4 ** z * b0) * (2 ** z * a0) ** 2 / (4 ** z * k0)
print(f"    pyramid level z (D = 2, a_z = 2^z a_0) with v2.0 beta(z), w(z) ~ 4^z: YM/current = {sp.simplify(ratio)}"
      f" = 4^z x (level-0 ratio); balanced iff beta(z) a_z^2 / k(z) is z-independent")
