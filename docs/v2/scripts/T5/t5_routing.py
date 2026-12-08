# T5 (E24, v2.0 §1 item 3): work and time bounds for permutation routing on the n x n x n nearest-neighbour mesh.
# [A] E sum_i ||i - pi(i)||_1 over uniform random permutations = N (n^2 - 1)/n  (exact formula vs Monte Carlo)
# [B] antipodal permutation i -> (n-1)1 - i: sum of distances (= 1.5 N n for even n), diameter 3(n-1),
#     packets crossing the mid-plane x = n/2 (bisection bound T >= N / (2 w n^2) with w = 1)
# [C] achievability on small meshes: synchronous dimension-order (x, y, z) greedy routing, one packet per directed
#     edge per step, farthest-remaining-first arbitration; makespan T and total work W versus the lower bounds
import os, sys, itertools, random
from collections import defaultdict
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
random.seed(24)

def cells(n): return list(itertools.product(range(n), repeat=3))
def l1(a, b): return sum(abs(x - y) for x, y in zip(a, b))

print("[A] random permutations: mean total L1 distance vs N (n^2-1)/n")
for n in (4, 6, 8, 10):
    C = cells(n); N = len(C); tot = 0.0; reps = 200
    for r in range(reps):
        P = C[:]; random.shuffle(P)
        tot += sum(l1(a, b) for a, b in zip(C, P))
    print(f"  n={n:2d} N={N:5d}: Monte Carlo {tot/reps:10.1f}   formula {N*(n*n-1)/n:10.1f}   N^(4/3) = {N**(4/3):9.1f}")

print("[B] antipodal permutation")
for n in (4, 8, 16, 32):
    C = cells(n); N = len(C)
    anti = {c: tuple(n - 1 - x for x in c) for c in C}
    S = sum(l1(c, anti[c]) for c in C)
    cross = sum(1 for c in C if c[0] < n / 2 and anti[c][0] >= n / 2)
    print(f"  n={n:2d} N={N:6d}: sum dist = {S} (1.5 N n = {1.5*N*n:.0f}); diameter bound T >= {3*(n-1)}; "
          f"packets crossing x = n/2: {cross} = N/2; bisection bound T >= N/(2 n^2) = {N/(2*n*n):.1f}")

def route(n, perm):
    """dimension-order greedy routing; returns (makespan, total hops)"""
    pos = {i: c for i, c in enumerate(perm.keys())}
    dst = {i: perm[c] for i, c in enumerate(perm.keys())}
    active = {i for i in pos if pos[i] != dst[i]}
    T = W = 0
    while active:
        T += 1
        want = defaultdict(list)
        for i in active:
            p, q = pos[i], dst[i]
            for ax in range(3):
                if p[ax] != q[ax]:
                    step = 1 if q[ax] > p[ax] else -1
                    nxt = list(p); nxt[ax] += step; nxt = tuple(nxt)
                    want[(p, nxt)].append(i); break
        for edge, lst in want.items():
            lst.sort(key=lambda i: -l1(pos[i], dst[i]))
            i = lst[0]; pos[i] = edge[1]; W += 1
            if pos[i] == dst[i]: active.discard(i)
        if T > 100 * n: break
    return T, W

print("[C] greedy dimension-order routing (capacity 1 per directed edge per step)")
for n in (4, 6, 8, 12):
    C = cells(n); N = len(C)
    P = C[:]; random.shuffle(P); rnd_perm = dict(zip(C, P))
    anti = {c: tuple(n - 1 - x for x in c) for c in C}
    for name, perm in (("random", rnd_perm), ("antipodal", anti)):
        T, W = route(n, perm)
        lbW = sum(l1(a, b) for a, b in perm.items()); lbT = max(l1(a, b) for a, b in perm.items())
        print(f"  n={n:2d} {name:9s}: makespan T = {T:3d} (lower bound {lbT:3d}; T/n = {T/n:.2f});  "
              f"work W = {W} (= sum of distances {lbW}); W / N^(4/3) = {W/N**(4/3):.3f}")
