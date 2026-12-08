"""Ideal 2-slot AG-MG hierarchy for uniform pi-flux (scalar colour; d_h copies are identical), W-cycle, work counter.
Level 0: A_0 = K0 + (delta - lambda_1) I on L x L; P_0 = canonical 2-slot prolongator (exact valley block space).
Levels z >= 1: A_z = Galerkin; P_z = per-slot piecewise-constant aggregation of 2x2 coarse sites (= block-QR of the
restricted exact test vectors). Coarsest level = 2 x 2 coarse sites (8 dofs), solved by a dense factorisation.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # write nothing next to the scripts or into cwd
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.linalg as sla
from t8_common import A_scalar, P_canonical, idx


def agg_P(Lz, dof):
    """Piecewise-constant 2x2 aggregation of an Lz x Lz periodic grid with `dof` decoupled components per site."""
    X, Y = np.meshgrid(np.arange(Lz // 2), np.arange(Lz // 2), indexing='ij')
    X = X.ravel(); Y = Y.ravel()
    nb = X.size
    rows, cols, vals = [], [], []
    for (dx, dy) in [(0, 0), (1, 0), (0, 1), (1, 1)]:
        site = idx(2 * X + dx, 2 * Y + dy, Lz)
        for a in range(dof):
            rows.append(site * dof + a); cols.append(np.arange(nb) * dof + a); vals.append(np.full(nb, 0.5))
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(Lz * Lz * dof, nb * dof))


class Hierarchy:
    def __init__(self, L, delta, smoother='scaled', omega0=0.14, rel=None):
        self.L, self.delta = L, delta
        A0 = A_scalar(L, delta)
        self.A = [A0]
        self.P = [P_canonical(L)]
        Lz = L // 2
        while True:
            Ac = (self.P[-1].T @ self.A[-1] @ self.P[-1]).tocsr()
            Ac.eliminate_zeros()
            self.A.append(Ac)
            if Lz <= 2:
                break
            self.P.append(agg_P(Lz, 2))
            Lz //= 2
        self.nlev = len(self.A)
        self.coarse_lu = sla.lu_factor(self.A[-1].toarray())
        lam = [spla.eigsh(Az, k=1, which='LA', return_eigenvectors=False, tol=1e-8)[0] if Az.shape[0] > 50
               else np.linalg.eigvalsh(Az.toarray()).max() for Az in self.A]
        self.lam_max = lam
        rel = omega0 * lam[0] if rel is None else rel
        if smoother == 'plain':
            self.omega = [omega0] * self.nlev
        else:
            self.omega = [omega0] + [rel / l for l in lam[1:]]
        self.flops = 0.0

    def smooth(self, z, x, b, nsweep=2):
        A, w = self.A[z], self.omega[z]
        for _ in range(nsweep):
            x = x + w * (b - A @ x)
            self.flops += 2 * A.nnz + 3 * A.shape[0]
        return x

    def cycle(self, z, b, x, gamma=2):
        if z == self.nlev - 1:
            self.flops += 2 * self.A[z].shape[0] ** 2
            return sla.lu_solve(self.coarse_lu, b)
        A, P = self.A[z], self.P[z]
        x = self.smooth(z, x, b)
        r = b - A @ x
        rc = P.T @ r
        self.flops += 2 * A.nnz + A.shape[0] + 2 * P.nnz
        ec = np.zeros(P.shape[1])
        g = gamma if z + 1 < self.nlev - 1 else 1
        for _ in range(g):
            ec = self.cycle(z + 1, rc, ec, gamma)
        x = x + P @ ec
        self.flops += 2 * P.nnz + A.shape[0]
        return self.smooth(z, x, b)

    def apply(self, b):
        """One W-cycle from zero initial guess = symmetric preconditioner B^{-1} b."""
        return self.cycle(0, b, np.zeros_like(b))

    def rho_W(self, tol=1e-10):
        """A-norm of the W-cycle error operator E = I - B^{-1}A (largest generalized eigenvalue of (A E, A))."""
        A = self.A[0].tocsc(); n = A.shape[0]
        lu = spla.splu(A)

        def AE(x):
            e = x - self.apply(A @ x)
            return A @ e
        op = spla.LinearOperator((n, n), matvec=AE, dtype=float)
        Minv = spla.LinearOperator((n, n), matvec=lu.solve, dtype=float)
        w = spla.eigsh(op, k=1, M=A, Minv=Minv, which='LA', tol=tol, return_eigenvectors=False)
        return float(w.max())

    def work_per_cycle(self):
        f0 = self.flops
        self.apply(np.random.default_rng(0).standard_normal(self.A[0].shape[0]))
        w = self.flops - f0
        self.flops = f0
        return w
