r"""
VC-3b: exact (closed-form) values of the floors found numerically in vc3_floors.py.

Observation from the numerical optimum (vc3_floors / explore):
  * 1+ + 5+ : the optimal frame is block diagonal (1+ line + a basis of 5+), and in it the
    Sylow-5 normaliser F20 acts by signed permutations (Delta4 = 0 on 20 elements), while
    Delta4 takes one common value Delta* on the other 100 elements.  (S5 acts 2-transitively on
    S5/F20, so F20\S5/F20 has 2 double cosets and Delta4 is constant on the non-trivial one.)
  * 4+ (each 4-block of 4+ + 4+) : the point stabiliser S4 acts by permutations, Delta4 = a on the
    other 96 elements.
This script builds those frames EXACTLY (sympy) and evaluates the floor
    floor = (1/4) * mean_{g in S5} Delta4(Q rho(g) Q^T).
Frames:
  5+ realised on V = {x in R^6 : sum x = 0}, rho_{5+}(g) = sgn(g) P6(g) (P6 = Sylow action).
     v = (a, b, c, c, c, c) (fixed by the Z4 fixing Sylow points 0 and 1),
     frame {rho(f) v : f in F20/Z4};  orthonormality <=> a^2 - 2ac - 5c^2 = 0, a+b+4c = 0, |v| = 1.
  4+ realised on {x in R^5 : sum x = 0}: v = (c, c, c, a, b) fixed by S3 = Stab(3) n Stab(4),
     frame {P(f) v : f in S4/S3}; orthonormality <=> a^2 + 8ac + 11c^2 = 0, a+b+3c = 0, |v| = 1.
"""
import os
import sys
import numpy as np
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s5lib import ELEMS, sign, perm_matrix, sylow_perm, CLASS_OF


def frame_from_orbit(v, mats_of_H, tol_name=""):
    """distinct lines rho(h) v, h in H (sympy vectors); returns list of distinct vectors up to sign."""
    out = []
    for M in mats_of_H:
        w = sp.simplify(M * v)
        if not any(sp.simplify(w - u) == sp.zeros(*w.shape) or sp.simplify(w + u) == sp.zeros(*w.shape) for u in out):
            out.append(w)
    return out


def evaluate(frame_vecs, rho_exact, label):
    Q = sp.Matrix.hstack(*frame_vecs).T          # rows = frame vectors (in ambient coordinates)
    # check orthonormality
    G = sp.simplify(Q * Q.T)
    assert G == sp.eye(Q.shape[0]), G
    vals = []
    for p in ELEMS:
        X = Q * rho_exact(p) * Q.T
        vals.append(sp.nsimplify(sp.simplify(Q.shape[0] - sum(x ** 4 for x in X))))
    vals_s = [sp.radsimp(sp.simplify(v)) for v in vals]
    distinct = sorted(set(vals_s), key=lambda z: float(z))
    mean = sp.radsimp(sp.simplify(sum(vals_s) / 120))
    print("%s: distinct Delta4 values %s with multiplicities %s"
          % (label, [str(z) + " = %.12f" % float(z) for z in distinct], [vals_s.count(z) for z in distinct]))
    print("    mean Delta4 = %s = %.12f ;  floor = mean/4 = %s = %.12f"
          % (mean, float(mean), sp.radsimp(mean / 4), float(mean / 4)))
    return mean


def five_plus():
    a, c = sp.symbols("a c", real=True)
    s6 = sp.sqrt(6)
    results = []
    for sgn_root in (+1, -1):
        ratio = 1 + sgn_root * s6                           # a = (1 +- sqrt6) c
        bc = -(ratio + 4)                                   # b = -(a + 4c)
        cval = 1 / sp.sqrt(ratio ** 2 + bc ** 2 + 4)
        v = sp.Matrix([ratio * cval, bc * cval, cval, cval, cval, cval])
        v = sp.simplify(v)
        # the Z4 fixing Sylow points 0 and 1 must fix v: check
        H = [p for p in ELEMS if sylow_perm(p)[0] == 0]                     # F20
        K = [p for p in H if sylow_perm(p)[1] == 1]
        assert len(H) == 20 and len(K) == 4
        rho = lambda p: sign(p) * sp.Matrix(perm_matrix(sylow_perm(p)).astype(int))
        for k in K:   # rho_{5+}(k) v = sgn(k) v  <=>  P6(k) v = v
            assert sp.simplify(sign(k) * rho(k) * v - v) == sp.zeros(6, 1)
        frame = frame_from_orbit(v, [rho(h) for h in H])
        assert len(frame) == 5
        print("5+ frame, a/c = 1 %s sqrt6:" % ("+" if sgn_root > 0 else "-"))
        results.append(evaluate(frame, rho, "   1+ + 5+ (5+ block)"))
    return results


def four_plus():
    s5 = sp.sqrt(5)
    res = []
    for sgn_root in (+1, -1):
        ratio = -4 + sgn_root * s5                          # a = (-4 +- sqrt5) c
        bc = -(ratio + 3)
        cval = 1 / sp.sqrt(ratio ** 2 + bc ** 2 + 3)
        v = sp.simplify(sp.Matrix([cval, cval, cval, ratio * cval, bc * cval]))
        H = [p for p in ELEMS if p[4] == 4]                 # S4 = Stab(4)
        rho = lambda p: sp.Matrix(perm_matrix(p).astype(int))
        frame = frame_from_orbit(v, [rho(h) for h in H])
        assert len(frame) == 4
        print("4+ frame, a/c = -4 %s sqrt5:" % ("+" if sgn_root > 0 else "-"))
        m = evaluate(frame, rho, "   4+ block")
        print("    => 4+ (+) 4+ with this frame in both blocks: floor = %s = %.12f"
              % (sp.radsimp(2 * m / 4), float(2 * m / 4)))
        res.append(m)
    return res


if __name__ == "__main__":
    five_plus()
    four_plus()
    print("reference: (3 - sqrt5)/2 = %.12f ; outline 0.381922 / 0.628647 / 0.600000" % ((3 - 5 ** 0.5) / 2))
