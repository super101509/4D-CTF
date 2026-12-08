"""
VC-3d: frame-tensor identity behind "floor = 0 <=> monomial".

For Q in O(d) with rows q_a put T_Q = sum_a q_a^{(x)4} (a symmetric 4-tensor, ||T_Q||^2 = d) and let
Pi be the orthogonal projector onto G-invariant 4-tensors, Pi T = (1/|G|) sum_g rho(g)^{(x)4} T.
Then
    mean_g Delta4(Q rho(g) Q^T) = d - ||Pi T_Q||^2 = ||(1 - Pi) T_Q||^2 ,
because sum_ab <q_a, rho(g) q_b>^4 = <T_Q, rho(g)^{(x)4} T_Q> and Pi is an orthogonal projector.
Checked numerically for random Q on 1+ + 5+ and 1+ + 1- + 4+.  Also prints dim Sym^4(V)^G for
the irreducible blocks (character formula), which controls how many quartic invariants the
floor optimisation sees.
"""
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s5lib import ELEMS, rep_from_spec, CHAR, CLASS_OF, compose, CLASS_SIZE
from floorlib import haar, deltas

rng = np.random.default_rng(31)


def check(spec):
    R = rep_from_spec(spec)
    d = R.shape[-1]
    worst = 0.0
    for _ in range(5):
        Q = haar(d, rng)
        T = np.zeros((d,) * 4)
        for q in Q:
            T += np.einsum("i,j,k,l->ijkl", q, q, q, q)
        PT = np.zeros_like(T)
        for Rg in R:
            PT += np.einsum("ai,bj,ck,dl,ijkl->abcd", Rg, Rg, Rg, Rg, T)
        PT /= len(R)
        lhs = deltas(Q, R)[0].mean()
        rhs = d - np.sum(PT * PT)
        rhs2 = np.sum((T - PT) ** 2)
        worst = max(worst, abs(lhs - rhs), abs(lhs - rhs2))
    print("   %-16s max |mean Delta4 - (d - ||Pi T||^2)|, |... - ||(1-Pi)T||^2| over 5 random Q: %.1e"
          % (" + ".join(spec), worst))


def sym4_invariants(name):
    reps = {}
    for p in ELEMS:
        reps.setdefault(CLASS_OF[p], p)
    tot = 0.0
    for c in range(7):
        g = reps[c]
        pw = [g]
        for _ in range(3):
            pw.append(compose(pw[-1], g))
        ch = [CHAR[name][CLASS_OF[h]] for h in pw]       # chi(g), chi(g^2), chi(g^3), chi(g^4)
        s4 = (ch[0] ** 4 + 6 * ch[0] ** 2 * ch[1] + 3 * ch[1] ** 2 + 8 * ch[0] * ch[2] + 6 * ch[3]) / 24
        tot += CLASS_SIZE[c] * s4
    return tot / 120


if __name__ == "__main__":
    check(["1+", "5+"])
    check(["1+", "1-", "4+"])
    for nm in ("4+", "5+", "5-", "6"):
        print("   dim Sym^4(%s)^S5 = %g" % (nm, sym4_invariants(nm)))
