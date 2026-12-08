"""Cross-check of v2.0 Sec.5 resonance gaps M(P,Q) = tr(P^T Q)/d_m over distinct pointers (max over g != e of chi(g)/d_m).
Embeddings: S5 in B6+ (5 coords + parity slot); S5 in B8+ (5 coords + 2 fixed + parity); S7 in B8+ (7 coords + parity)."""
import itertools, numpy as np
def sign(p):
    s, seen = 1, [False] * len(p)
    for i in range(len(p)):
        if not seen[i]:
            j, L = i, 0
            while not seen[j]:
                seen[j] = True; j = p[j]; L += 1
            s *= (-1) ** (L - 1)
    return s
def spectrum(k, extra_fixed, dm):
    vals = set()
    for p in itertools.permutations(range(k)):
        if list(p) == list(range(k)):
            continue
        fix = sum(1 for i in range(k) if p[i] == i)
        chi = fix + extra_fixed + sign(p)
        vals.add(round(chi / dm, 6))
    return sorted(vals)
for name, k, ef, dm in [("S5 in B6+", 5, 0, 6), ("S5 in B8+ (3x1+ + 1- + 4+)", 5, 2, 8), ("S7 in B8+", 7, 0, 8)]:
    sp = spectrum(k, ef, dm)
    print(f"{name}: distinct-pointer resonance values {sp}; max = {max(sp)} -> gap ({max(sp)}, 1)")
