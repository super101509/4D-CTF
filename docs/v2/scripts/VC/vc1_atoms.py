"""
VC-1: Thm A.1 -- transitive real monomial (signed-permutation) representations of S5.

A signed-permutation representation decomposes along the orbits of G on the lines {+-e_a};
a transitive one is Ind_H^G chi with H = stabiliser of the line R e_a and chi : H -> {+1,-1}
the sign with which H acts on e_a.  Conversely Ind_H^G chi is realised by signed permutation
matrices in the basis of coset representatives.  So the transitive ("atomic") monomial
representations of degree <= 8 are exactly Ind_H^G chi with [G:H] <= 8.

This script
  1. enumerates ALL subgroups of S5 (closure under adding elements), groups them into
     conjugacy classes (expect 156 subgroups, 19 classes);
  2. for every subgroup class and every homomorphism chi : H -> {+-1} computes the induced
     character, decomposes it into irreducibles, and builds the signed-permutation matrices
     explicitly (checking homomorphism + character);
  3. prints the atoms of degree <= 8 (and, for reference, the full list up to degree 16);
  4. checks the labelling: the action on the 6 Sylow-5 subgroups is 1+ + 5-.
"""
import os
import sys
import itertools
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from s5lib import (ELEMS, E, compose, inverse, sign, CLASS_OF, CLASS_SIZE, CHAR, decompose,
                   name_of, perm_matrix, sylow_perm, CLASS_NAMES)


def closure(gens):
    H = {E}
    frontier = [E]
    gens = list(gens)
    while frontier:
        new = []
        for h in frontier:
            for g in gens:
                x = compose(h, g)
                if x not in H:
                    H.add(x)
                    new.append(x)
        frontier = new
    return frozenset(H)


def all_subgroups():
    subs = {frozenset([E])}
    frontier = [frozenset([E])]
    while frontier:
        new = []
        for H in frontier:
            for g in ELEMS:
                if g in H:
                    continue
                K = closure(list(H) + [g])
                if K not in subs:
                    subs.add(K)
                    new.append(K)
        frontier = new
    return subs


def conj_set(H, x):
    xi = inverse(x)
    return frozenset(compose(compose(x, h), xi) for h in H)


def sign_characters(H):
    """all homomorphisms chi : H -> {+1,-1}, as dicts."""
    H = list(H)
    # a minimal generating set (greedy)
    gens = []
    cur = frozenset([E])
    for h in sorted(H, key=lambda p: -len(closure([p]))):
        if h not in cur:
            gens.append(h)
            cur = closure(gens)
        if len(cur) == len(H):
            break
    chars = []
    for vals in itertools.product([1, -1], repeat=len(gens)):
        # extend multiplicatively by BFS over words; check consistency
        chi = {E: 1}
        frontier = [E]
        ok = True
        while frontier and ok:
            new = []
            for h in frontier:
                for g, v in zip(gens, vals):
                    x = compose(h, g)
                    val = chi[h] * v
                    if x in chi:
                        if chi[x] != val:
                            ok = False
                            break
                    else:
                        chi[x] = val
                        new.append(x)
                if not ok:
                    break
            frontier = new
        if ok and all(chi[compose(a, b)] == chi[a] * chi[b] for a in H for b in H):
            chars.append(chi)
    return chars


def induced_character(H, chi):
    """Ind_H^G chi on the 7 classes."""
    reps = {}
    for p in ELEMS:
        reps.setdefault(CLASS_OF[p], p)
    out = []
    for c in range(7):
        g = reps[c]
        tot = 0
        for x in ELEMS:
            y = compose(compose(inverse(x), g), x)
            if y in H:
                tot += chi[y]
        out.append(tot / len(H))
    return out


def induced_matrices(H, chi):
    """explicit signed-permutation matrices of Ind_H^G chi in the coset-representative basis."""
    cosets = []
    reps = []
    seen = set()
    for x in ELEMS:
        if x in seen:
            continue
        C = frozenset(compose(x, h) for h in H)
        cosets.append(C)
        reps.append(x)
        seen |= C
    m = len(reps)
    mats = {}
    for g in ELEMS:
        M = np.zeros((m, m))
        for i, x in enumerate(reps):
            gx = compose(g, x)
            j = next(k for k in range(m) if gx in cosets[k])
            h = compose(inverse(reps[j]), gx)       # gx = x_j h
            M[j, i] = chi[h]
        mats[g] = M
    return mats


def main():
    subs = all_subgroups()
    print("number of subgroups of S5:", len(subs))
    classes = []
    remaining = set(subs)
    while remaining:
        H = next(iter(remaining))
        cl = {conj_set(H, x) for x in ELEMS}
        classes.append(sorted(cl, key=lambda s: sorted(s))[0])
        remaining -= cl
    classes.sort(key=lambda H: -len(H))
    print("number of conjugacy classes of subgroups:", len(classes))
    print("orders of class representatives:", [len(H) for H in classes])

    atoms = {}
    print("\nAll Ind_H^G chi (chi : H -> {+-1}) with [G:H] <= 16:")
    for H in classes:
        idx = 120 // len(H)
        if idx > 16:
            continue
        for chi in sign_characters(H):
            ch = induced_character(H, chi)
            dec = decompose(ch)
            mats = induced_matrices(H, chi)
            # sanity: signed permutation, homomorphism, character
            err = 0.0
            for g in ELEMS:
                M = mats[g]
                assert np.all(np.isin(M, [-1.0, 0.0, 1.0])) and np.all(np.abs(M).sum(0) == 1)
                err = max(err, abs(np.trace(M) - ch[CLASS_OF[g]]))
            for g in ELEMS[::11]:
                for h in ELEMS[::13]:
                    err = max(err, np.abs(mats[compose(g, h)] - mats[g] @ mats[h]).max())
            chi_triv = all(v == 1 for v in chi.values())
            ctype = sorted({tuple(sorted(map(len, []))) for _ in [0]})
            label = name_of(dec)
            print("  |H|=%3d  [G:H]=%2d  chi=%-7s  Ind = %-16s  (explicit matrices: err %.1e)"
                  % (len(H), idx, "trivial" if chi_triv else "sign-like", label, err))
            if idx <= 8:
                atoms[label] = (len(H), idx)
    print("\nAtoms of degree <= 8 (distinct isomorphism classes):", len(atoms))
    for k, v in sorted(atoms.items(), key=lambda kv: (kv[1][1], kv[0])):
        print("   degree %d : %-12s (|H| = %d)" % (v[1], k, v[0]))
    claimed = {"1+", "1-", "1+ + 1-", "1+ + 4+", "1- + 4-", "1+ + 5-", "1- + 5+"}
    print("outline list matches:", set(atoms) == claimed)

    # labelling check: Sylow-5 conjugation action
    chi6 = [0] * 7
    for p in ELEMS:
        chi6[CLASS_OF[p]] = np.trace(perm_matrix(sylow_perm(p)))
    print("\nSylow-5 action character on classes", CLASS_NAMES, "=", chi6, "->", name_of(decompose(chi6)))
    print("5+ (our label) has character", CHAR["5+"][1], "on a transposition;",
          "5- has", CHAR["5-"][1])
    # the other non-trivial induced rep from F20
    print("Ind_{F20}(sgn|F20) =", name_of(decompose([chi6[c] * CHAR["1-"][c] for c in range(7)])))


if __name__ == "__main__":
    main()
