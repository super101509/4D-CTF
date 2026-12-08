"""
VC-5: Thm A.3.

Part 1 -- Cayley maps.  C(A) = (I - A)^{-1}(I + A), A skew.
  * image of a single C = { R in SO(d) : -1 not an eigenvalue of R }  (R + I = 2 (I - A)^{-1}).
  * double Cayley R = C(A1) C(A2) is onto SO(d): take the principal square root S of R
    (real Schur form, rotation angles theta_k in (-pi, pi] halved); S has no eigenvalue -1, so
    S = C(A) with A = (S - I)(S + I)^{-1}, and R = C(A) C(A).  Moreover ||A||_2 = tan(max|theta|/4) <= 1.
  Tested on Haar-random rotations and on adversarial ones with eigenvalue -1 of multiplicity
  2, 4, ..., d (d even) and on rotations near them.

Part 2 -- what the readiness gate
      Ready = (S1_tok_exact = 120/120) and (min_n sigma_min(Q4^T R_n Q4) >= 0.50)
  does and does not guarantee.  Reading tested (outline gives no formal definition):
    Stage-1 readout of token g = argmax_k (W_read R_g v_init)_k (1-of-5 label y(g) = g(0)),
    Q4 = range of C_skew (top-4 eigenvectors) computed from the R_n themselves.
  Constructed: families {R_g} in SO(6) that pass both gate conditions but
    (a) are far from any homomorphism (R_{gh} != R_g R_h), and
    (b) have det(Q4^T R_g Q4) of the wrong sign for chosen odd g (so the D_odd step mislabels them).
  Proved guarantee: sigma_min(M_n) >= 0.5 makes sign det M_n stable under any perturbation of R_n
  with operator norm < 0.5.
"""
import os
import sys
import numpy as np
from scipy.linalg import expm, schur, solve

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s5lib import ELEMS, sign, compose, IDX, rep_from_spec
from floorlib import haar

rng = np.random.default_rng(17)


def cayley(A):
    I = np.eye(A.shape[0])
    return solve(I - A, I + A)


def inv_cayley(S):
    I = np.eye(S.shape[0])
    # A = (S - I)(S + I)^{-1}
    return solve((S + I).T, (S - I).T).T


def principal_sqrt_SO(R):
    """principal square root of R in SO(d): real Schur form T = Z^T R Z is block diagonal (R normal)
    with 1x1 blocks +-1 and 2x2 rotation blocks; halve every rotation angle in (-pi, pi]; the 1x1
    blocks equal to -1 (even in number since det R = 1) are paired up and replaced by a rotation
    by pi/2 in the plane of the pair."""
    T, Z = schur(R, output="real")
    d = R.shape[0]
    Ts = np.zeros_like(T)
    minus = []
    i = 0
    while i < d:
        if i + 1 < d and abs(T[i + 1, i]) > 1e-12:
            blk = T[i:i + 2, i:i + 2]
            th = np.arctan2(blk[1, 0] - blk[0, 1], blk[0, 0] + blk[1, 1])
            c, s = np.cos(th / 2), np.sin(th / 2)
            Ts[i:i + 2, i:i + 2] = [[c, -s], [s, c]]
            i += 2
        else:
            if T[i, i] > 0:
                Ts[i, i] = 1.0
            else:
                minus.append(i)
            i += 1
    assert len(minus) % 2 == 0, "odd number of -1 eigenvalues (det R != 1?)"
    for a, b in zip(minus[0::2], minus[1::2]):
        Ts[a, a] = Ts[b, b] = 0.0
        Ts[a, b], Ts[b, a] = -1.0, 1.0
    return Z @ Ts @ Z.T


def part1():
    print("=" * 78)
    print("Part 1: single and double Cayley maps")
    for d in (4, 6, 8, 16):
        R = np.eye(d)
        R[0, 0] = R[1, 1] = -1.0
        print("   d=%2d: R = diag(-1,-1,1,..): det(R+I) = %.1f -> not in the image of a single Cayley map" %
              (d, np.linalg.det(R + np.eye(d))))
        # near it the single-Cayley parameter blows up
        for eps in (1e-2, 1e-4, 1e-6):
            W = np.zeros((d, d))
            W[0, 1], W[1, 0] = -(np.pi - eps), (np.pi - eps)
            Rn = expm(W)
            print("        rotation by pi - %.0e: ||C^{-1}(R)||_2 = %.3e" % (eps, np.linalg.norm(inv_cayley(Rn), 2)))
        worst_err, worst_A = 0.0, 0.0
        tests = [haar(d, rng) for _ in range(300)]
        tests = [Q if np.linalg.det(Q) > 0 else Q @ np.diag([-1] + [1] * (d - 1)) for Q in tests]
        # adversarial: eigenvalue -1 with multiplicity 2m, conjugated by a random rotation
        for m in range(1, d // 2 + 1):
            for _ in range(20):
                D = np.eye(d)
                D[: 2 * m, : 2 * m] = -np.eye(2 * m)
                V = haar(d, rng)
                tests.append(V @ D @ V.T)
                # and a tiny perturbation of it
                A = rng.standard_normal((d, d))
                A = (A - A.T) * 1e-9
                tests.append(V @ D @ V.T @ expm(A))
        for R in tests:
            S = principal_sqrt_SO(R)
            A = inv_cayley(S)
            err = np.abs(cayley(A) @ cayley(A) - R).max()
            worst_err = max(worst_err, err)
            worst_A = max(worst_A, np.linalg.norm(A, 2))
            assert np.abs(A + A.T).max() < 1e-8
        print("        double Cayley C(A)C(A) = R on %d test rotations (incl. eigenvalue -1 of every even"
              " multiplicity): max error %.1e, max ||A||_2 = %.6f (<= 1)" % (len(tests), worst_err, worst_A))


def cskew_Q4(R, k4=4):
    C = np.zeros(R.shape[1:])
    for Rn in R:
        S = Rn - Rn.T
        C += S.T @ S
    ev, V = np.linalg.eigh(C / len(R))
    return V[:, -k4:], V[:, :-k4]


def readout_setup(Rideal):
    """choose v_init and W_read such that argmax W_read R_g v_init = g(0) for all g (ideal map)."""
    # ideal: R_g = diag(P_g, sgn g) (in some basis); v_init = e_0 + small slot component
    d = Rideal.shape[1]
    v = np.zeros(d)
    v[0] = 1.0
    v[5] = 0.3
    W = np.zeros((5, d))
    W[:, :5] = np.eye(5)
    return v, W


def gate(R, v, W):
    tok = sum(int(np.argmax(W @ R[i] @ v) == p[0]) for i, p in enumerate(ELEMS))
    Q4, Qc = cskew_Q4(R)
    smin = min(np.linalg.svd(Q4.T @ Rn @ Q4, compute_uv=False).min() for Rn in R)
    return tok, smin, Q4, Qc


def hom_defect(R):
    worst = 0.0
    for i, p in enumerate(ELEMS[::3]):
        for j, q in enumerate(ELEMS[::7]):
            pq = compose(p, q)
            worst = max(worst, np.linalg.norm(R[IDX[pq]] - R[IDX[p]] @ R[IDX[q]], 2))
    return worst


def part2():
    print("=" * 78)
    print("Part 2: readiness gate (reading: single probe v_init, 1-of-5 label g(0))")
    # ideal monomial rep diag(P_g, sgn g)
    from s5lib import perm_matrix
    R0 = np.array([np.block([[perm_matrix(p), np.zeros((5, 1))], [np.zeros((1, 5)), np.array([[sign(p)]])]])
                   for p in ELEMS])
    v, W = readout_setup(R0)
    tok, smin, Q4, Qc = gate(R0, v, W)
    print("   ideal rho: S1_tok_exact = %d/120, min sigma_min = %.3f, homomorphism defect = %.1e"
          % (tok, smin, hom_defect(R0)))
    # stabiliser construction: R'_g = R_g Z_g with Z_g v = v and Z_g preserving the 4+ block.
    # 4+ block = sum-zero subspace of the first 5 coords; v's 4+-component u = e0 - 1/5 * 1.
    B = np.zeros((6, 4))
    from s5lib import _B5
    B[:5, :] = _B5
    u = B.T @ v                                   # coordinates of v's 4+-component
    u /= np.linalg.norm(u)
    # orthonormal basis of u^perp inside the 4-dim block
    Uc = np.linalg.svd(np.eye(4) - np.outer(u, u))[0][:, :3]
    # (a) random rotations in u^perp (SO(3)) -> non-homomorphic family
    Ra = []
    for i, p in enumerate(ELEMS):
        S3 = haar(3, rng)
        if np.linalg.det(S3) < 0:
            S3[:, 0] *= -1
        Z4 = np.outer(u, u) + Uc @ S3 @ Uc.T          # 4x4, fixes u, det +1
        Z = np.eye(6) + B @ (Z4 - np.eye(4)) @ B.T     # acts on the 4+ block only
        Ra.append(R0[i] @ Z)
    Ra = np.array(Ra)
    tok, smin, Q4a, _ = gate(Ra, v, W)
    print("   (a) R'_g = rho(g) Z_g, Z_g random in Stab(v) n SO(4+ block): S1_tok_exact = %d/120,"
          " min sigma_min = %.3f -> Ready = %s ; homomorphism defect max||R'_gh - R'_g R'_h||_2 = %.3f"
          % (tok, smin, tok == 120 and smin >= 0.5, hom_defect(Ra)))
    # (b) parity flip for the odd elements of a chosen set: reflection in the 4+ block fixing u
    #     composed with a reflection of the complement (1+ (+) 1- plane) fixing v's complement part.
    vc = v - B @ (B.T @ v)                           # component of v in the 1+ (+) 1- plane
    # 1+ direction (1,1,1,1,1,0)/sqrt5 and 1- direction e5
    e1p = np.array([1, 1, 1, 1, 1, 0]) / np.sqrt(5)
    e1m = np.array([0, 0, 0, 0, 0, 1.0])
    a, b = vc @ e1p, vc @ e1m
    w = (-b * e1p + a * e1m) / np.hypot(a, b)        # unit vector in the plane, orthogonal to vc
    Hc = np.eye(6) - 2 * np.outer(w, w)              # reflection fixing vc, acts in the plane only
    n0 = B @ Uc[:, 0]
    H4 = np.eye(6) - 2 * np.outer(n0, n0)            # reflection in the 4+ block fixing u
    Zflip = H4 @ Hc                                  # det +1, fixes v, preserves both blocks
    assert abs(np.linalg.det(Zflip) - 1) < 1e-12 and np.allclose(Zflip @ v, v)
    flip = [i for i, p in enumerate(ELEMS) if sign(p) < 0][:30]
    Rb = R0.copy()
    for i in flip:
        Rb[i] = R0[i] @ Zflip
    tok, smin, Q4b, Qcb = gate(Rb, v, W)
    M = np.einsum("ia,nij,jb->nab", Q4b, Rb, Q4b)
    wrong = sum(int((np.linalg.det(M[i]) < 0) != (sign(p) < 0)) for i, p in enumerate(ELEMS))
    print("   (b) parity-flipped family (30 odd elements composed with a det+1 map fixing v):"
          " S1_tok_exact = %d/120, min sigma_min = %.3f -> Ready = %s ; elements whose det(Q4^T R Q4)"
          " sign mislabels parity: %d ; homomorphism defect %.3f"
          % (tok, smin, tok == 120 and smin >= 0.5, wrong, hom_defect(Rb)))
    # guarantee: perturbation stability of sign det M_n
    worst = 1e9
    for _ in range(2000):
        i = rng.integers(120)
        E = rng.standard_normal((6, 6))
        E *= 0.499 / np.linalg.norm(E, 2)
        Mi = Q4.T @ R0[i] @ Q4
        Mp = Q4.T @ (R0[i] + E) @ Q4
        worst = min(worst, np.sign(np.linalg.det(Mi)) * np.linalg.det(Mp))
    print("   guarantee check: sigma_min(M_n) >= 0.5 and ||E||_2 < 0.5 => sign det(M_n + Q4^T E Q4) unchanged;"
          " min over 2000 random E of sign(det M)det(M+dM) = %.4f (> 0)" % worst)


if __name__ == "__main__":
    part1()
    part2()
