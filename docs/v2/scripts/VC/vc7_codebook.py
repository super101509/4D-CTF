"""
VC-7: "S10 needs a 3.35 GB codebook / > 230 ms" (outline §4.3 item 4).

1. Storage of all 10! elements as dense matrices, d = 10 (permutation matrices) or d = 11
   (S10 < B11+ with parity slot, the outline's d_m = k+1 convention), FP32 / FP64, in GB (1e9 B),
   GiB (2^30 B) and "MiB/1000".
2. Time of a brute-force nearest-codeword search (max_P tr(P^T X)), measured on the S8 (d=9) and
   S9 (d=10) codebooks and extrapolated linearly in codebook bytes to S10 (d=11).
3. Codebook-free decoding: row-wise argmax (O(d^2)) and Hungarian / linear_sum_assignment
   (O(d^3)) for noisy elements of rho(S10) < B11+, with the O(d^2) structural membership check;
   timing and agreement with the exact nearest codeword (checked against brute force for S7).
"""
import math
import time
import itertools
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.linalg import expm

rng = np.random.default_rng(3)


def perm_sign(p):
    s, seen = 1, [False] * len(p)
    for i in range(len(p)):
        if not seen[i]:
            j, L = i, 0
            while not seen[j]:
                seen[j] = True
                j = p[j]
                L += 1
            if L % 2 == 0:
                s = -s
    return s


def storage():
    n = math.factorial(10)
    print("10! = %d elements" % n)
    for d in (10, 11):
        for nm, b in (("FP32", 4), ("FP64", 8)):
            B = n * d * d * b
            print("   d=%2d %s : %13d bytes = %.3f GB = %.3f GiB = %.1f MiB (-> '%.2f GB' if MiB/1000)"
                  % (d, nm, B, B / 1e9, B / 2 ** 30, B / 2 ** 20, B / 2 ** 20 / 1000))
    # index-only codebook (one byte per entry of the permutation + sign bit) for comparison
    print("   compact storage (perm as 10 bytes): %.1f MB" % (n * 10 / 1e6))


def codebook(k):
    """rho(S_k) < B_{k+1}^+ as an array (k!, (k+1)^2) of FP64 and the list of permutations."""
    perms = list(itertools.permutations(range(k)))
    d = k + 1
    C = np.zeros((len(perms), d, d))
    for i, p in enumerate(perms):
        C[i, list(p), list(range(k))] = 1.0
        C[i, k, k] = perm_sign(p)
    return C.reshape(len(perms), d * d), perms


def noisy(k, p, ang_deg):
    d = k + 1
    P = np.zeros((d, d))
    P[list(p), list(range(k))] = 1.0
    P[k, k] = perm_sign(p)
    A = rng.standard_normal((d, d))
    A = (A - A.T) / 2
    A *= np.deg2rad(ang_deg) / np.linalg.norm(A, 2)
    return P @ expm(A), P


def decode_argmax(X):
    k = X.shape[0] - 1
    rows = np.argmax(np.abs(X[:, :k]), axis=0)     # image of column j
    return rows


def decode_hungarian(X):
    k = X.shape[0] - 1
    r, c = linear_sum_assignment(-X[:k, :k])       # maximise sum X[r, c] (unsigned perms)
    p = np.empty(k, dtype=int)
    p[c] = r
    return p


def is_in_rhoSk(P):
    """O(d^2) structural check: top-left block an unsigned permutation, slot sign = perm sign."""
    k = P.shape[0] - 1
    B = P[:k, :k]
    if not (np.all((B == 0) | (B == 1)) and np.all(B.sum(0) == 1) and np.all(B.sum(1) == 1)):
        return False
    if P[k, :k].any() or P[:k, k].any():
        return False
    p = tuple(int(np.argmax(B[:, j])) for j in range(k))
    return P[k, k] == perm_sign(p)


def timing():
    print("brute-force nearest-codeword search (FP64, one query, numpy GEMV):")
    rates = []
    for k in (8, 9):
        C, perms = codebook(k)
        X, P = noisy(k, perms[rng.integers(len(perms))], 8.0)
        x = X.reshape(-1)
        C @ x  # warm-up
        reps = 5
        t = time.perf_counter()
        for _ in range(reps):
            i = int(np.argmax(C @ x))
        dt = (time.perf_counter() - t) / reps
        ok = np.array_equal(C[i].reshape(k + 1, k + 1), P)
        print("   S%d: codebook %.1f MB, %.1f ms per query, correct=%s" % (k, C.nbytes / 1e6, dt * 1e3, ok))
        rates.append(C.nbytes / dt)
        del C
    B10 = math.factorial(10) * 121 * 8
    print("   extrapolated S10 (d=11, %.2f GB FP64) at the measured S9 rate: %.0f ms per query"
          % (B10 / 1e9, B10 / rates[-1] * 1e3))


def decoding():
    print("codebook-free decoding of noisy rho(S10) < B11+ elements:")
    k = 10
    for ang in (5.0, 20.0, 30.0):
        n_ok_a = n_ok_h = 0
        T = 200
        ta = th = 0.0
        for _ in range(T):
            p = tuple(rng.permutation(k))
            X, P = noisy(k, p, ang)
            t = time.perf_counter()
            pa = decode_argmax(X)
            ta += time.perf_counter() - t
            t = time.perf_counter()
            ph = decode_hungarian(X)
            th += time.perf_counter() - t
            n_ok_a += tuple(pa) == p
            n_ok_h += tuple(ph) == p
        print("   max rotation angle %4.1f deg : argmax correct %d/%d (%.1f us), Hungarian correct %d/%d (%.1f us)"
              % (ang, n_ok_a, T, ta / T * 1e6, n_ok_h, T, th / T * 1e6))
    # membership check timing
    X, P = noisy(k, tuple(rng.permutation(k)), 5.0)
    p = decode_hungarian(X)
    Pd = np.zeros((k + 1, k + 1))
    Pd[p, np.arange(k)] = 1.0
    Pd[k, k] = perm_sign(tuple(p))
    t = time.perf_counter()
    for _ in range(1000):
        ok = is_in_rhoSk(Pd)
    print("   structural membership check: %s, %.1f us" % (ok, (time.perf_counter() - t) / 1000 * 1e6))
    # agreement of Hungarian with exact nearest codeword (brute force), S7
    C, perms = codebook(7)
    agree = 0
    T = 300
    for _ in range(T):
        X, P = noisy(7, perms[rng.integers(len(perms))], 35.0)
        i = int(np.argmax(C @ X.reshape(-1)))
        ph = decode_hungarian(X)
        s = perm_sign(tuple(ph))
        # nearest over rho(S7): compare Hungarian (ignores the slot) to the brute force
        agree += tuple(ph) == perms[i]
    print("   S7, 35-deg noise: Hungarian(top block) == brute-force nearest codeword in %d/%d cases" % (agree, T))


def murty_nearest_rhoSk(X, max_pops=10000):
    """exact nearest element of rho(S_k) < B_{k+1}^+ (Frobenius) WITHOUT a codebook:
    maximise w(sigma) + sgn(sigma) x, w(sigma) = sum_j X[sigma(j), j], x = X[k, k].
    sigma_1 = best assignment (Hungarian); sigma_2 = best assignment of the other parity, found by
    Murty's ranked enumeration of assignments (stop at the first one of the other parity)."""
    import heapq
    k = X.shape[0] - 1
    W = X[:k, :k]
    x = X[k, k]
    BIG = 1e6

    def solve_sub(forced, forbidden):
        C = -W.copy()
        for (i, j) in forbidden:
            C[i, j] = BIG
        for (i, j) in forced:
            C[i, :] = BIG
            C[:, j] = BIG
            C[i, j] = -W[i, j]
        r, c = linear_sum_assignment(C)
        if C[r, c].max() >= BIG / 2:
            return None
        p = np.empty(k, dtype=int)
        p[c] = r
        return -C[r, c].sum(), tuple(int(v) for v in p)

    first = solve_sub((), ())
    w1, s1 = first
    par1 = perm_sign(s1)
    heap = [(-w1, 0, s1, (), ())]
    cnt = 1
    pops = 0
    while heap and pops < max_pops:
        negw, _, sol, forced, forbidden = heapq.heappop(heap)
        pops += 1
        if perm_sign(sol) != par1:
            w2, s2 = -negw, sol
            break
        # partition: edges of sol as (row=sol[j], col=j)
        edges = [(sol[j], j) for j in range(k) if (sol[j], j) not in forced]
        f = list(forced)
        for e in edges:
            child = solve_sub(tuple(f), tuple(forbidden) + (e,))
            if child is not None:
                heapq.heappush(heap, (-child[0], cnt, child[1], tuple(f), tuple(forbidden) + (e,)))
                cnt += 1
            f.append(e)
    else:
        raise RuntimeError("no assignment of the other parity found")
    c1 = w1 + par1 * x
    c2 = w2 - par1 * x
    return (s1 if c1 >= c2 else s2), pops


def exact_projection_check():
    print("exact nearest element of rho(S_k) without codebook (Hungarian + Murty for the other parity):")
    for k in (5, 7):
        C, perms = codebook(k)
        agree = 0
        T = 300 if k == 5 else 150
        maxpops = 0
        for _ in range(T):
            ang = rng.uniform(10, 90)
            X, P = noisy(k, perms[rng.integers(len(perms))], ang)
            X = X + 0.3 * rng.standard_normal(X.shape)      # far outside any basin
            i = int(np.argmax(C @ X.reshape(-1)))
            s, pops = murty_nearest_rhoSk(X)
            agree += tuple(s) == perms[i]
            maxpops = max(maxpops, pops)
        print("   S%d: Murty-based exact projection == brute-force codebook argmax in %d/%d heavy-noise cases"
              " (max Murty pops %d)" % (k, agree, T, maxpops))
    k = 10
    t_tot = 0.0
    maxpops = 0
    for _ in range(50):
        X, P = noisy(k, tuple(rng.permutation(k)), 60.0)
        X = X + 0.3 * rng.standard_normal(X.shape)
        t = time.perf_counter()
        s, pops = murty_nearest_rhoSk(X)
        t_tot += time.perf_counter() - t
        maxpops = max(maxpops, pops)
    print("   S10 (d=11), heavy noise: mean %.2f ms per exact projection (max Murty pops %d), no codebook"
          % (t_tot / 50 * 1e3, maxpops))


if __name__ == "__main__":
    storage()
    timing()
    decoding()
    exact_projection_check()
