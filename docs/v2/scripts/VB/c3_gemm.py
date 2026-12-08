"""VB-3: count dense matrix products (GEMMs) in one regeneration step
   A_k = h mu skew(X^T X^{o3}); Y = X (I + A + A^2/2); X_{k+1} = R_NS^m(Y).
Every d x d by d x d product is routed through a counting wrapper; elementwise ops are not GEMMs.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from vb_lib import regen_step

count = {'gemm': 0}
def mm(a, b):
    count['gemm'] += 1
    return a @ b

def step_counted(X, h, mu=8.0, m=1):
    d = X.shape[0]
    I = np.eye(d)
    C = X * X * X                       # Hadamard cube: elementwise, not a GEMM
    M = mm(X.T, C)                      # GEMM 1
    A = h * mu * 0.5 * (M - M.T)        # elementwise
    A2 = mm(A, A)                       # GEMM 2
    T = I + A + 0.5 * A2                # elementwise
    Y = mm(X, T)                        # GEMM 3
    for _ in range(m):
        G = mm(Y.T, Y)                  # GEMM 4 (symmetric: SYRK possible)
        Y = 0.5 * mm(Y, 3 * I - G)      # GEMM 5
    return Y

rng = np.random.default_rng(0)
for d in (6, 8, 16):
    X = np.linalg.qr(rng.standard_normal((d, d)))[0]
    for m in (1, 2, 3):
        count['gemm'] = 0
        Y = step_counted(X, 0.0025, m=m)
        ref = regen_step(X, 0.0025, m=m)
        print(f"d={d:2d} m={m}: GEMMs per step = {count['gemm']} (formula 3+2m = {3 + 2 * m}); "
              f"max |counted - reference| = {np.max(np.abs(Y - ref)):.1e}; flops ~ {count['gemm']} x 2d^3 = {count['gemm'] * 2 * d ** 3}")
# Extra products if the observables are monitored every step
print("Per-step monitoring: Delta4(X) needs no GEMM (elementwise); delta_perp(X)=||X^T X - I||_F needs 1 extra GEMM "
      "(X_{k+1}^T X_{k+1} is not otherwise formed); det(X)>0 needs an LU (entry gate only).")
print("Alternative expansion Y = X + XA + (XA)A/2 would cost 2 GEMMs instead of A^2 (1) + X*T2 (1): same count.")
