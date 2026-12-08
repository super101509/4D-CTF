"""
VC-6: resonance spectra M(P,Q) = tr(P^T Q)/d_m over distinct pointers P != Q.

For pointers forming a group image rho(G): tr(rho(g)^T rho(h)) = chi(g^{-1} h), so the spectrum
is { chi(k)/d : k != e }.  Computed both by brute force over explicit matrices and by characters.

Embeddings:
  d=6 : rho(sigma) = diag(P_sigma, sgn sigma)                       (1+ + 1- + 4+,  v1.1 / v2.0)
        and the other monomial SO(6) embedding 1+ + 1- + 4-
  d=8 : rho(S5) < rho(S7) < B8+ : sigma in S5 fixes two of 7 letters, diag(P7(sigma), sgn sigma)
        rho(S7) < B8+ : all 5040 elements of S7
        3*1+ + 1- + 4+ in an irrep-adapted (non-monomial) basis
        the other monomial SO(8) embeddings (including the Sylow-5 atom ones)
        the whole crystal B8+ (signed permutation matrices of det +1; max by argument + check)
        unsigned embeddings WITHOUT parity slot (det = sgn, not in SO(8)) for comparison
"""
import os
import sys
import itertools
import numpy as np
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s5lib import ELEMS, sign, perm_matrix, rep_from_spec, CHAR, CLASS_NAMES, CLASS_OF


def spectrum_bruteforce(mats, d):
    """distinct values of tr(P^T Q)/d over ordered pairs P != Q (mats: array (n,d,d))."""
    n = len(mats)
    flat = mats.reshape(n, -1)
    T = flat @ flat.T                         # tr(P^T Q)
    iu = ~np.eye(n, dtype=bool)
    vals = np.unique(np.round(T[iu], 9))
    return [Fraction(int(round(v)), d) for v in vals]


def show(name, vals):
    mx = max(vals)
    print("   %-46s spectrum %s ; max = %s = %.4f ; gap (%.4f, 1.0000)"
          % (name, "{" + ", ".join(str(v) for v in vals) + "}", mx, float(mx), float(mx)))
    return mx


def main():
    print("d_m = 6")
    rho6 = np.array([np.block([[perm_matrix(p), np.zeros((5, 1))], [np.zeros((1, 5)), np.array([[sign(p)]])]])
                     for p in ELEMS])
    assert all(abs(np.linalg.det(M) - 1) < 1e-12 for M in rho6)
    m6 = show("rho(S5) = diag(P_sigma, sgn) in B6+", spectrum_bruteforce(rho6, 6))
    show("1+ + 1- + 4- (other monomial SO(6) embedding)", spectrum_bruteforce(rep_from_spec(["1+", "1-", "4-"]), 6))
    print("   tau = 0.75 : margins %.4f (below) / %.4f (above)" % (0.75 - m6, 1 - 0.75))

    print("d_m = 8")
    rho8 = []
    for p in ELEMS:
        p7 = tuple(list(p) + [5, 6])
        M = np.zeros((8, 8))
        M[:7, :7] = perm_matrix(p7)
        M[7, 7] = sign(p)
        rho8.append(M)
    rho8 = np.array(rho8)
    assert all(abs(np.linalg.det(M) - 1) < 1e-12 for M in rho8)
    m8 = show("rho(S5) < rho(S7) < B8+", spectrum_bruteforce(rho8, 8))
    # S7
    S7 = list(itertools.permutations(range(7)))
    rhoS7 = np.zeros((len(S7), 8, 8))
    for i, p in enumerate(S7):
        rhoS7[i, :7, :7] = perm_matrix(p)
        rhoS7[i, 7, 7] = sign(p)
    # spectrum of S7 by the identity element row only (group: spectrum = {chi(k)/8 : k != e})
    tr = np.einsum("nii->n", rhoS7)
    vals = sorted({Fraction(int(round(t)), 8) for t, p in zip(tr, S7) if p != tuple(range(7))})
    show("rho(S7) < B8+ (all 5040 elements)", vals)
    show("3*1+ + 1- + 4+ (irrep-adapted basis)", spectrum_bruteforce(rep_from_spec(["1+"] * 3 + ["1-", "4+"]), 8))
    for spec in (["1+"] * 3 + ["1-", "4-"], ["1+", "1-", "1-", "1-", "4+"], ["1+", "1-", "1-", "1-", "4-"],
                 ["1+", "1+", "1-", "5-"], ["1+", "1-", "1-", "5+"]):
        show(" + ".join(spec), spectrum_bruteforce(rep_from_spec(spec), 8))
    # full B8+ : max trace of P != I is d-2 (a 90-degree rotation in one coordinate plane)
    P = np.eye(8)
    P[:2, :2] = [[0, -1], [1, 0]]
    print("   whole crystal B8+: max_{P != I} tr(P)/8 = 6/8 = 0.75 (attained by a 90-deg coordinate-plane"
          " rotation, det=%+.0f, tr=%.0f); B6+: 4/6 = 0.667" % (np.linalg.det(P), np.trace(P)))
    # exhaustive check of the B_d^+ max for d = 4, 5, 6 (small enough)
    for d in (4, 5, 6):
        best = -1e9
        for perm in itertools.permutations(range(d)):
            Pm = perm_matrix(perm)
            for signs in itertools.product([1, -1], repeat=d):
                M = Pm * np.array(signs)[None, :]
                if np.linalg.det(M) < 0 or np.array_equal(M, np.eye(d)):
                    continue
                best = max(best, np.trace(M))
        print("      exhaustive B%d+ : max tr over P != I = %d = d - 2" % (d, best))
    # unsigned embeddings without parity slot (det = sgn; NOT in SO(8))
    u1 = np.array([np.block([[perm_matrix(p), np.zeros((5, 3))], [np.zeros((3, 5)), np.eye(3)]]) for p in ELEMS])
    show("diag(P5(sigma), I3)  [det = sgn, not in SO(8)]", spectrum_bruteforce(u1, 8))
    print("   tau^(8) = 0.875 : margins %.4f (below, to max over distinct pointers) / %.4f (above)"
          % (0.875 - m8, 1 - 0.875))
    print("   midpoint of the true gap = %.4f" % ((float(m8) + 1) / 2))
    print("d_m = 16 (rho(S5) < rho(S15) < B16+ = 11*1+ + 1- + 4+)")
    m16 = show("11*1+ + 1- + 4+", spectrum_bruteforce(rep_from_spec(["1+"] * 11 + ["1-", "4+"]), 16))
    print("   general: rho(S_{d-1}) < B_d^+ (and S5 inside it): max M = (d-3)/d (3-cycles), so the gap is"
          " (1 - 3/d, 1); ||P-Q||_F^2 = 2d(1-M) >= 6 for distinct pointers at every d;"
          " gap midpoint tau_d = 1 - 3/(2d): d=6 -> %.4f, d=8 -> %.4f, d=16 -> %.4f"
          % (1 - 3 / 12, 1 - 3 / 16, 1 - 3 / 32))
    # characters: per class value for 3*1+ + 1- + 4+
    chi = [3 * CHAR["1+"][c] + CHAR["1-"][c] + CHAR["4+"][c] for c in range(7)]
    print("   character of 3*1+ + 1- + 4+ by class", dict(zip(CLASS_NAMES, chi)), "-> max over non-identity = 5 (3-cycles)")


if __name__ == "__main__":
    main()
