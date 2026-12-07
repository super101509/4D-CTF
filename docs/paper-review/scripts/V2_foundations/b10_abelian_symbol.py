# Abelian (U(1) ~ SO(2)) Fourier symbol of the YM part of (3.22) as printed:
#   dA_mu/dt = -eta * g^-2 * sum_nu d_nu (d_nu A_mu - d_mu A_nu)
import sympy as sp
k1, k2, k3, eta, g = sp.symbols('k1 k2 k3 eta g', positive=True)
k = sp.Matrix([k1, k2, k3])
# operator on plane wave A = eps e^{i k.x}:  d_nu -> i k_nu
M = sp.zeros(3, 3)
for mu in range(3):
    for lam in range(3):
        # coefficient of eps_lam in sum_nu (i k_nu)(i k_nu delta_{mu lam} - i k_mu delta_{nu lam})
        s = sum((sp.I * k[nu]) * ((sp.I * k[nu]) * (1 if mu == lam else 0) - (sp.I * k[mu]) * (1 if nu == lam else 0)) for nu in range(3))
        M[mu, lam] = sp.simplify(s)
printed = (-eta / g**2) * M          # printed (3.22), YM part
correct = (+eta / g**2) * M          # gradient descent of (1/4g^2) int |F|^2
print('eigenvalues (growth rates) printed :', sp.simplify(printed.eigenvals()))
print('eigenvalues (growth rates) correct :', sp.simplify(correct.eigenvals()))
