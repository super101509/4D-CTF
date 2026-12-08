"""T6 referee check for the anharmonicity estimate after Prop. 6.16 (IR-Coarse RB).
For a unit coarse mode p (column space of P) with stiffness h = p^T H p, the quartic energy lam/4 sum_i phi_i^4
restricted to phi = c p is (lam sum_i p_i^4)/4 c^4, so the dimensionless anharmonicity of that mode is
    g(p) = lam T sum_i p_i^4 / h^2 ,   and   sum_i p_i^4 >= 1/N  (Cauchy-Schwarz).
Lattice: L x L periodic, H = -Laplacian + xi^-2.  Coarse spaces: block-constant (N_c blocks of N_b = N/N_c sites)
and spectral (lowest N_c eigenvectors).  Printed: g/(lam T) of the softest Ritz mode of P^T H P, the largest
g/(lam T) over all Ritz modes, and the reference values xi^4/N and xi^4/N_b.
Run: OMP_NUM_THREADS=1 python3 -I t6_ref_ir_softmode.py   (prints only, writes nothing)
"""
import numpy as np

L = 32
N = L * L


def laplacian_periodic(L):
    n = L * L
    H = np.zeros((n, n))
    for x in range(L):
        for y in range(L):
            i = x * L + y
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                j = ((x + dx) % L) * L + (y + dy) % L
                H[i, i] += 1.0
                H[i, j] -= 1.0
    return H


Lap = laplacian_periodic(L)
evals, evecs = np.linalg.eigh(Lap)


def block_P(Nc):
    b = int(round(np.sqrt(N // Nc)))          # block side
    nb_side = L // b
    P = np.zeros((N, Nc))
    for x in range(L):
        for y in range(L):
            P[x * L + y, (x // b) * nb_side + (y // b)] = 1.0
    return P / np.sqrt(b * b)


for xi in (15.0, 50.0):
    H = Lap + np.eye(N) / xi ** 2
    print("xi = %g: reference xi^4/N = %.1f" % (xi, xi ** 4 / N))
    for kind in ("block", "spectral"):
        for Nc in (1, 4, 16, 64, 256):
            P = block_P(Nc) if kind == "block" else evecs[:, :Nc]
            Q, _ = np.linalg.qr(P)
            hc, V = np.linalg.eigh(Q.T @ H @ Q)
            modes = Q @ V                                  # unit Ritz vectors
            s4 = np.sum(modes ** 4, axis=0)
            g = s4 / hc ** 2
            Nb = N // Nc
            print("  %-8s N_c=%3d: softest Ritz mode h = %.4e, sum p^4 = %.4e, g/(lam T) = %.1f ; max over Ritz modes %.1f ; "
                  "xi^4/N_b = %.1f" % (kind, Nc, hc[0], s4[0], g[0], g.max(), xi ** 4 / Nb))
