"""Probe the 'discrete gauge maximum principle' step of Theorem 5.14(iv) (proof B.5(iii)).

Toy: one coarse parent P with a Slot-1 (Haar-wavelet) variable y in R^d, four mem children
phi_c in R^d with radial Higgs V = lam/4 (|phi|^2 - r0^2)^2, Slot-1 strain
 (c2w/2) |y - 1/4 sum_c eps_c U_c phi_c|^2, transports U_c = I.  NO boundary force (F_max = 0),
so the theorem's argument would give max_c |phi_c| <= r0 at every equilibrium.

Case A: Slot-1 parent has no other energy term (paper's assumption)  -> residual vanishes.
Case B: Slot-1 parent additionally carries an isotropic mass alpha/2 |y|^2 (alpha >= 0 is allowed
        for 'interior' nodes by the theorem's hypotheses) -> residual need not vanish.
We relax by gradient descent from a 'mixed-sign' start and report max |phi_c|.
"""
import numpy as np

def relax(alpha, c2w=2.0, lam=1.0, r0=1.0, d=1, steps=200000, lr=1e-3, x0=None):
    eps = np.array([1.0, 1.0, -1.0, -1.0])
    phi = np.array(x0, dtype=float).reshape(4, d)
    y = np.zeros(d)
    for _ in range(steps):
        r = y - 0.25 * (eps[:, None] * phi).sum(0)
        g_phi = lam * ((phi ** 2).sum(1, keepdims=True) - r0 ** 2) * phi - c2w * 0.25 * eps[:, None] * r[None, :]
        g_y = c2w * r + alpha * y
        phi -= lr * g_phi
        y -= lr * g_y
    r = y - 0.25 * (eps[:, None] * phi).sum(0)
    gnorm = np.abs(lam * ((phi ** 2).sum(1, keepdims=True) - r0 ** 2) * phi - c2w * 0.25 * eps[:, None] * r[None, :]).max()
    return np.linalg.norm(phi, axis=1), np.linalg.norm(r), gnorm

for alpha in (0.0, 2.0, 20.0):
    norms, res, g = relax(alpha, x0=[1.0, 1.0, 1.0, -1.0])
    print(f"alpha_Slot1={alpha:5.1f}: |phi_c| = {np.round(norms, 4)}, max = {norms.max():.4f} (claimed bound r0 = 1), "
          f"Slot-1 residual = {res:.3e}, max |grad| = {g:.1e}")
