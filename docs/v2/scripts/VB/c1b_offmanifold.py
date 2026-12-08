"""VB-1b: plausible readings of the undefined Lemma B.1 items ('exact off-manifold defect propagation',
'generator deviation', polar-factor perturbation) -- exact identity + bounds used in VB-6b.
 (P) Y = X T2(A):  Y^T Y - I = T2^T (X^T X - I) T2 + A^4/4   (exact)
     => delta_perp(Y) <= (1 + ||A||_2^4/4) delta_perp(X) + ||A||_F^4/(8 sqrt2)
 (G) ||skew(X^T X^{o3}) - skew(Q^T Q^{o3})||_F <= eta [M^2 (sqrt d + eta) + M^2 + M + 1],  Q = polar X,
     eta = ||X - Q||_F, M = max(max|X_ab|, 1)
 (C) polar perturbation: ||polar(H T) - polar(T)||_F <= 2 ||(H - I) T||_F / (s_min(HT) + s_min(T))
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from vb_lib import *

rng = np.random.default_rng(4242)
wP = 0; wPb = 0; wG = 0; wC = 0
for d in (3, 6, 8, 16):
    for _ in range(1500):
        Q = rand_SO(d, rng) if rng.random() < 0.5 else coord_planes_rot(d, rng.uniform(0, 0.8, size=rng.integers(1, d // 2 + 1)))[0]
        K = sym(rng.standard_normal((d, d))); K *= rng.choice([1e-6, 1e-3, 0.05]) / np.linalg.norm(K)
        X = Q @ (np.eye(d) + K)
        A = rand_skew(d, rng, rng.choice([0.01, 0.1, 0.5]))
        T = T2(A)
        Y = X @ T
        lhs = Y.T @ Y - np.eye(d)
        rhs = T.T @ (X.T @ X - np.eye(d)) @ T + 0.25 * np.linalg.matrix_power(A, 4)
        wP = max(wP, np.max(np.abs(lhs - rhs)) / max(1e-300, np.max(np.abs(lhs))))
        bound = (1 + np.linalg.norm(A, 2) ** 4 / 4) * dperp(X) + np.linalg.norm(A, 'fro') ** 4 / (8 * SQ2)
        wPb = max(wPb, dperp(Y) / bound)
        Qp = polar(X)
        eta = np.linalg.norm(X - Qp)
        M = max(np.max(np.abs(X)), 1.0)
        gdev = np.linalg.norm(skew(X.T @ X ** 3) - skew(Qp.T @ Qp ** 3))
        if eta > 0:
            wG = max(wG, gdev / (eta * (M * M * (np.sqrt(d) + eta) + M * M + M + 1)))
        H = Qp.T @ X
        sm = lambda Z: np.linalg.svd(Z, compute_uv=False).min()
        num = np.linalg.norm(polar(H @ T) - polar(T))
        den = 2 * np.linalg.norm((H - np.eye(d)) @ T) / (sm(H @ T) + sm(T))
        if den > 0:
            wC = max(wC, num / den)
print(f"(P) max rel residual of Y^TY-I = T^T(X^TX-I)T + A^4/4: {wP:.2e}; max delta_perp(Y)/bound = {wPb:.6f} (<=1)")
print(f"(G) max generator deviation / bound = {wG:.6f} (<=1)")
print(f"(C) max ||polar(HT)-polar(T)|| / [2||(H-I)T||/(s_min(HT)+s_min(T))] = {wC:.6f} (<=1)")
print("Note: when H commutes with T2(A) the polar factor of H T2 equals polar(T2) = exp(Delta2(A)) exactly; the deviation is "
      "driven by [H, A + A^2/2] (first order in ||H-I|| and ||A||).")
