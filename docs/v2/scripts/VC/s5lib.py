"""
s5lib.py -- shared helpers for task VC (S5 representation theory checks).

Conventions
-----------
* A permutation of {0,...,4} is a tuple p with p[i] = image of i.
  Composition: (p*q)(i) = p[q[i]]  (apply q first).
* P_sigma is the 5x5 matrix with P e_i = e_{p(i)}, so P_{p*q} = P_p P_q.
* Conjugacy classes (index : representative : size):
    0 : e          : 1
    1 : (12)       : 10   (transpositions)
    2 : (12)(34)   : 15
    3 : (123)      : 20
    4 : (123)(45)  : 20
    5 : (1234)     : 30
    6 : (12345)    : 24
* Irreducible characters (real; S5 irreps are all of real type):
    1+ trivial, 1- sign, 4+ standard (= permutation rep minus trivial),
    4- = 4+ (x) sign,
    5+ : the 5-dim irrep with character +1 on a transposition (Specht module S^(3,2)),
    5- = 5+ (x) sign : character -1 on a transposition (Specht module S^(2,2,1)),
    6  = Lambda^2(4+)  (Specht module S^(3,1,1)).
  With this labelling, the permutation action of S5 on its 6 Sylow-5 subgroups
  (= PGL(2,5) acting on the projective line over F_5) is 1+ (+) 5-  (checked in vc1_atoms.py).
"""
import itertools
import numpy as np

N = 5
ELEMS = list(itertools.permutations(range(N)))          # 120 permutations
IDX = {p: i for i, p in enumerate(ELEMS)}
E = tuple(range(N))


def compose(p, q):
    return tuple(p[q[i]] for i in range(len(q)))


def inverse(p):
    inv = [0] * len(p)
    for i, pi in enumerate(p):
        inv[pi] = i
    return tuple(inv)


def cycle_type(p):
    seen = set()
    ct = []
    for i in range(len(p)):
        if i in seen:
            continue
        j, L = i, 0
        while j not in seen:
            seen.add(j)
            j = p[j]
            L += 1
        ct.append(L)
    return tuple(sorted(ct, reverse=True))


def sign(p):
    return int(np.prod([(-1) ** (L - 1) for L in cycle_type(p)]))


CT_ORDER = [(1, 1, 1, 1, 1), (2, 1, 1, 1), (2, 2, 1), (3, 1, 1), (3, 2), (4, 1), (5,)]
CLASS_NAMES = ["e", "(12)", "(12)(34)", "(123)", "(123)(45)", "(1234)", "(12345)"]
CLASS_OF = {p: CT_ORDER.index(cycle_type(p)) for p in ELEMS}
CLASS_SIZE = [sum(1 for p in ELEMS if CLASS_OF[p] == c) for c in range(7)]

CHAR = {
    "1+": [1, 1, 1, 1, 1, 1, 1],
    "1-": [1, -1, 1, 1, -1, -1, 1],
    "4+": [4, 2, 0, 1, -1, 0, -1],
    "4-": [4, -2, 0, 1, 1, 0, -1],
    "5+": [5, 1, 1, -1, 1, -1, 0],
    "5-": [5, -1, 1, -1, -1, 1, 0],
    "6":  [6, 0, -2, 0, 0, 0, 1],
}
IRREPS = ["1+", "1-", "4+", "4-", "5+", "5-", "6"]
DIM = {k: v[0] for k, v in CHAR.items()}


def char_inner(chi1, chi2):
    """<chi1, chi2> for class-function vectors (real characters)."""
    return sum(CLASS_SIZE[c] * chi1[c] * chi2[c] for c in range(7)) / 120.0


def decompose(chi):
    """multiplicities of irreps in a class function chi (list of 7 numbers)."""
    out = {}
    for k in IRREPS:
        m = char_inner(chi, CHAR[k])
        if abs(m - round(m)) > 1e-9:
            raise ValueError("non-integral multiplicity %s %g" % (k, m))
        if round(m):
            out[k] = int(round(m))
    return out


def name_of(mults):
    """canonical string such as '3*1+ + 1- + 4+'."""
    parts = []
    for k in IRREPS:
        m = mults.get(k, 0)
        if m == 1:
            parts.append(k)
        elif m > 1:
            parts.append("%d*%s" % (m, k))
    return " + ".join(parts)


def perm_matrix(p):
    n = len(p)
    P = np.zeros((n, n))
    for i, pi in enumerate(p):
        P[pi, i] = 1.0
    return P


def _sum_zero_basis(n):
    """orthonormal basis (n x (n-1)) of the sum-zero hyperplane of R^n."""
    A = np.eye(n) - np.ones((n, n)) / n
    U, s, _ = np.linalg.svd(A)
    return U[:, : n - 1]


# ---- Sylow-5 subgroups and the conjugation action on them -------------------------
def _cyclic_closure(g):
    H = [E]
    x = g
    while x != E:
        H.append(x)
        x = compose(x, g)
    return frozenset(H)


SYLOW5 = sorted({_cyclic_closure(p) for p in ELEMS if CLASS_OF[p] == 6}, key=lambda s: sorted(s))
assert len(SYLOW5) == 6


def sylow_perm(p):
    """permutation of the 6 Sylow-5 subgroups induced by conjugation x -> p x p^-1."""
    pi = inverse(p)
    img = []
    for S in SYLOW5:
        T = frozenset(compose(compose(p, x), pi) for x in S)
        img.append(SYLOW5.index(T))
    return tuple(img)


# ---- explicit orthogonal irreps --------------------------------------------------
_B5 = _sum_zero_basis(5)
_B6 = _sum_zero_basis(6)


def _lambda2(M):
    n = M.shape[0]
    pairs = list(itertools.combinations(range(n), 2))
    L = np.zeros((len(pairs), len(pairs)))
    for r, (i, j) in enumerate(pairs):
        for c, (k, l) in enumerate(pairs):
            L[r, c] = M[i, k] * M[j, l] - M[i, l] * M[j, k]
    return L


def irrep_matrix(name, p):
    s = sign(p)
    if name == "1+":
        return np.array([[1.0]])
    if name == "1-":
        return np.array([[float(s)]])
    if name in ("4+", "4-", "6"):
        M4 = _B5.T @ perm_matrix(p) @ _B5
        if name == "4+":
            return M4
        if name == "4-":
            return s * M4
        return _lambda2(M4)
    if name in ("5+", "5-"):
        M5m = _B6.T @ perm_matrix(sylow_perm(p)) @ _B6      # 5- (character -1 on transpositions)
        return M5m if name == "5-" else s * M5m
    raise KeyError(name)


def blockdiag(blocks):
    d = sum(b.shape[0] for b in blocks)
    M = np.zeros((d, d))
    o = 0
    for b in blocks:
        k = b.shape[0]
        M[o:o + k, o:o + k] = b
        o += k
    return M


def rep_from_spec(spec):
    """spec: list of irrep names (with repetition). Returns array (120, d, d) in ELEMS order."""
    return np.array([blockdiag([irrep_matrix(k, p) for k in spec]) for p in ELEMS])


def spec_from_mults(mults):
    spec = []
    for k in IRREPS:
        spec += [k] * mults.get(k, 0)
    return spec


def check_irreps(verbose=True):
    """verify homomorphism, orthogonality and characters of the explicit irreps."""
    worst = 0.0
    for k in IRREPS:
        mats = {p: irrep_matrix(k, p) for p in ELEMS}
        for p in ELEMS:
            M = mats[p]
            worst = max(worst, np.abs(M.T @ M - np.eye(M.shape[0])).max())
            worst = max(worst, abs(np.trace(M) - CHAR[k][CLASS_OF[p]]))
        for p in ELEMS[::7]:
            for q in ELEMS[::5]:
                worst = max(worst, np.abs(mats[compose(p, q)] - mats[p] @ mats[q]).max())
    if verbose:
        print("explicit irreps: max deviation (orthogonality, character, homomorphism) = %.2e" % worst)
    return worst


def char_table_ok():
    G = np.array([[char_inner(CHAR[a], CHAR[b]) for b in IRREPS] for a in IRREPS])
    return np.allclose(G, np.eye(7))


def det_sign_on_transposition(mults):
    """det(rho(transposition)) = (-1)^{#(-1)-eigenvalues}; #(-1) = (dim - chi(t))/2 per irrep."""
    neg = 0
    for k, m in mults.items():
        neg += m * (DIM[k] - CHAR[k][1]) // 2
    return (-1) ** neg


def delta4(X):
    return X.shape[-1] - np.sum(X ** 4, axis=(-2, -1))


if __name__ == "__main__":
    print("character table orthonormal:", char_table_ok())
    print("class sizes:", CLASS_SIZE)
    check_irreps()
