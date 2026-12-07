"""Checks for Lemma 4.1 (S5 -> SO(6) resonance gap) and Torture Test 1 mismatches."""
import itertools
import numpy as np

n = 5

def perm_matrix(p):
    # p is a tuple with p[i] = image of i ; matrix sends e_i -> e_{p[i]}
    M = np.zeros((n, n))
    for i, j in enumerate(p):
        M[j, i] = 1.0
    return M

def sign(p):
    s = 1
    seen = [False] * n
    for i in range(n):
        if not seen[i]:
            j = i
            L = 0
            while not seen[j]:
                seen[j] = True
                j = p[j]
                L += 1
            if L % 2 == 0:
                s = -s
    return s

def rho(p):
    R = np.zeros((6, 6))
    R[:5, :5] = perm_matrix(p)
    R[5, 5] = sign(p)
    return R

def cycle_type(p):
    seen = [False] * n
    ct = []
    for i in range(n):
        if not seen[i]:
            j = i; L = 0
            while not seen[j]:
                seen[j] = True; j = p[j]; L += 1
            ct.append(L)
    return tuple(sorted(ct, reverse=True))

perms = list(itertools.permutations(range(n)))
mats = [rho(p) for p in perms]
assert all(abs(np.linalg.det(M) - 1) < 1e-12 for M in mats)
M_res = lambda P, Q: np.trace(P.T @ Q) / 6.0

# Lemma 4.1: max over g != h
best = -9; dmin = 99
for a in range(120):
    for b in range(120):
        if a == b:
            continue
        m = M_res(mats[a], mats[b])
        best = max(best, m)
        dmin = min(dmin, np.linalg.norm(mats[a] - mats[b]) ** 2)
print("max_{g!=h} M =", best, " min ||g-h||_F^2 =", dmin)

# table by cycle type relative to identity
table = {}
for p, Mt in zip(perms, mats):
    ct = cycle_type(p)
    table.setdefault(ct, set()).add(round(M_res(Mt, np.eye(6)), 6))
for ct in sorted(table):
    print(ct, table[ct])

# Torture Test 1: P_A = rho((01234)), P_B = P_A^2, P_C = rho((01)(23))
def from_cycles(cycles):
    p = list(range(n))
    for c in cycles:
        for i in range(len(c)):
            p[c[i]] = c[(i + 1) % len(c)]
    return tuple(p)

PA = rho(from_cycles([(0, 1, 2, 3, 4)]))
PB = PA @ PA
PC = rho(from_cycles([(0, 1), (2, 3)]))
g = PA
for name, P, L in [("A", PA, 6), ("B", PB, 6), ("C", PC, 4)]:
    D2 = np.linalg.norm(P - g) ** 2
    print(f"corridor {name}: L={L}, M(P,g)={M_res(P, g):.4f}, Delta^2={D2:.3f}, Delta^2/L^2={D2 / L**2:.4f}")

# B_6^+ check: max resonance among distinct signed permutations with det +1
# (only spot check: 90-degree rotation in one plane)
R = np.eye(6); R[0, 0] = 0; R[1, 1] = 0; R[0, 1] = -1; R[1, 0] = 1
print("B6+ worst-case resonance example (90deg plane rotation):", M_res(R, np.eye(6)))
