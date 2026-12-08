"""
VC-2: faithful representations S5 -> SO(d) (d = 6, 7, 8; counts also for d <= 16),
and which of them are real monomial (sum of the atoms Ind_H chi, [G:H] <= d).

* A rep is given by irrep multiplicities.  Its determinant is a linear character
  (trivial or sign), fixed by the value on a transposition: det = (-1)^{#(-1)-eigenvalues}.
* Normal subgroups of S5: 1, A5, S5 -> faithful iff some constituent of dim > 1 occurs
  (A5 acts trivially exactly on 1+ and 1-).
* Monomial iff the multiset of irreps is a sum of atoms (atoms of degree <= d from vc1_atoms;
  for d <= 9 they are the 7 atoms of Thm A.1; degree-10..16 atoms are listed for d >= 10).
* Also reported: whether the O(d)-class splits into two SO(d)-classes (happens iff the
  centraliser of the image in O(d) lies in SO(d), i.e. iff every isotypic component has even
  dimension, for representations with only real-type constituents).
"""
import os
import sys
import itertools
from functools import lru_cache

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s5lib import IRREPS, DIM, CHAR, name_of, det_sign_on_transposition

# atoms (from vc1_atoms.py output), as multiplicity vectors in IRREPS order
ATOMS = {
    "1+": {"1+": 1}, "1-": {"1-": 1}, "1+ + 1-": {"1+": 1, "1-": 1},
    "1+ + 4+": {"1+": 1, "4+": 1}, "1- + 4-": {"1-": 1, "4-": 1},
    "1+ + 5-": {"1+": 1, "5-": 1}, "1- + 5+": {"1-": 1, "5+": 1},
    # degree 10, 12, 15 atoms (needed only for d >= 10)
    "1+ + 4+ + 5+": {"1+": 1, "4+": 1, "5+": 1}, "4- + 6": {"4-": 1, "6": 1},
    "4+ + 6": {"4+": 1, "6": 1}, "1- + 4- + 5-": {"1-": 1, "4-": 1, "5-": 1},
    "1+ + 1- + 4+ + 4-": {"1+": 1, "1-": 1, "4+": 1, "4-": 1},
    "1+ + 1- + 5+ + 5-": {"1+": 1, "1-": 1, "5+": 1, "5-": 1}, "2*6": {"6": 2},
    "1+ + 4+ + 5+ + 5-": {"1+": 1, "4+": 1, "5+": 1, "5-": 1}, "4- + 5- + 6": {"4-": 1, "5-": 1, "6": 1},
    "4+ + 5+ + 6": {"4+": 1, "5+": 1, "6": 1}, "1- + 4- + 5+ + 5-": {"1-": 1, "4-": 1, "5+": 1, "5-": 1},
}
# NOTE: for d >= 16 further atoms of index 20, 24, 30, ... would be needed; we stop at d = 16
# and include all atoms of degree <= 16 (index 1,2,5,6,10,12,15).


def vec(m):
    return tuple(m.get(k, 0) for k in IRREPS)


ATOM_VECS = [vec(a) for a in ATOMS.values()]


@lru_cache(maxsize=None)
def is_monomial(v):
    if all(x == 0 for x in v):
        return True
    for a in ATOM_VECS:
        if all(x >= y for x, y in zip(v, a)):
            if is_monomial(tuple(x - y for x, y in zip(v, a))):
                return True
    return False


def reps_of_degree(d):
    dims = [DIM[k] for k in IRREPS]
    out = []

    def rec(i, rem, cur):
        if i == len(IRREPS):
            if rem == 0:
                out.append(tuple(cur))
            return
        for m in range(rem // dims[i] + 1):
            rec(i + 1, rem - m * dims[i], cur + [m])
    rec(0, d, [])
    return out


def splits_in_SO(v):
    # all S5 irreps are of real type; centraliser in O(d) = prod O(m_k) acting on multiplicity
    # spaces; it contains a det -1 element iff some m_k * dim_k ... : element -1 on one copy of
    # irrep k has det (-1)^{dim_k}; a reflection in O(m_k) tensored with I_{dim_k} has det
    # (-1)^{dim_k}.  So the centraliser meets O(d)\SO(d) iff some constituent has odd dimension.
    return not any(v[i] > 0 and DIM[k] % 2 == 1 for i, k in enumerate(IRREPS))


def main():
    for d in (6, 7, 8):
        print("=" * 78)
        print("d = %d : faithful representations S5 -> SO(%d) (up to isomorphism)" % (d, d))
        cnt = 0
        mono = 0
        for v in reps_of_degree(d):
            m = {k: v[i] for i, k in enumerate(IRREPS) if v[i]}
            faithful = any(v[i] > 0 and DIM[k] > 1 for i, k in enumerate(IRREPS))
            if not faithful or det_sign_on_transposition(m) != 1:
                continue
            cnt += 1
            mon = is_monomial(v)
            mono += mon
            print("   %-22s monomial=%-5s  O(%d)-class splits into 2 SO(%d)-classes: %s"
                  % (name_of(m), mon, d, d, splits_in_SO(v)))
        print("   total %d faithful, %d monomial, %d non-monomial" % (cnt, mono, cnt - mono))
    print("=" * 78)
    print("counts for d = 2..16 (faithful into SO(d), up to isomorphism; monomial; SO-classes):")
    for d in range(2, 17):
        cnt = mono = socl = 0
        for v in reps_of_degree(d):
            m = {k: v[i] for i, k in enumerate(IRREPS) if v[i]}
            faithful = any(v[i] > 0 and DIM[k] > 1 for i, k in enumerate(IRREPS))
            if not faithful or det_sign_on_transposition(m) != 1:
                continue
            cnt += 1
            mono += is_monomial(v)
            socl += 2 if splits_in_SO(v) else 1
        print("   d=%2d : %3d faithful reps (%3d monomial), %3d SO(d)-conjugacy classes of embeddings"
              % (d, cnt, mono, socl))


if __name__ == "__main__":
    main()
