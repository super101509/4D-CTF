# T5 (referee): constructive upper bound for permutation routing on the n x n x n nearest-neighbour mesh.
# Run: OMP_NUM_THREADS=1 python3 -I t5_routing_ub.py   (a few seconds)
# Output: a table for n = 4..12 (two random and one antipodal permutation each), then a stress test over odd and
# small n (random and structured permutations).
#
# Claim checked (Proposition 5.13(c) of the final chapter): every permutation pi of the N = n^3 cells can be routed in
# at most 5n synchronous steps, with exactly one payload per cell after every step and at most one payload per directed
# edge per step; the total number of hops is at most 5nN = 5 N^{4/3}.
# Construction: five phases of line permutations.  Phase 1 permutes inside x-lines, phases 2-4 permute inside each
# x-plane (three line phases: y-lines, z-lines, y-lines), phase 5 permutes inside x-lines.  The intermediate
# coordinates come from proper edge colourings of regular bipartite multigraphs (Koenig: a k-regular bipartite
# multigraph is the union of k perfect matchings), computed here by repeated perfect matchings.  Each line phase is
# realised by odd-even transposition sort, which sorts n keys in at most n rounds (each round = one time step;
# a swap moves two payloads across one edge in opposite directions).
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import linear_sum_assignment


def colour_regular_bipartite(pairs, nv, k):
    """pairs: list of (a, b) edges of a k-regular bipartite multigraph on nv + nv vertices.
    Returns a colour in range(k) per edge, proper at every vertex (Koenig decomposition into perfect matchings)."""
    M = np.zeros((nv, nv), dtype=np.int64)
    for a, b in pairs:
        M[a, b] += 1
    assert (M.sum(axis=0) == k).all() and (M.sum(axis=1) == k).all()
    cols = {}
    for c in range(k):
        r, cidx = linear_sum_assignment(-(M > 0).astype(float))
        assert (M[r, cidx] > 0).all(), "no perfect matching on the support (contradicts Hall)"
        for a, b in zip(r, cidx):
            cols.setdefault((a, b), []).append(c)
            M[a, b] -= 1
    assert (M == 0).all()
    out = []
    for a, b in pairs:
        out.append(cols[(a, b)].pop())
    return out


def oets_rounds(keys):
    """odd-even transposition sort of a list of distinct keys; returns (rounds used, hops, sorted?)"""
    keys = list(keys); n = len(keys); hops = 0; rounds = 0
    for r in range(n):
        if all(keys[i] < keys[i + 1] for i in range(n - 1)):
            break
        for i in range(r % 2, n - 1, 2):
            if keys[i] > keys[i + 1]:
                keys[i], keys[i + 1] = keys[i + 1], keys[i]; hops += 2
        rounds += 1
    return rounds, hops, all(keys[i] < keys[i + 1] for i in range(n - 1))


def line_phase(pos, target_coord, axis, n):
    """All payloads move inside lines parallel to `axis`; payload p goes to coordinate target_coord[p] on that axis.
    The targets must form a permutation of each line.  Returns (time = max rounds over lines, hops)."""
    lines = {}
    for p, c in enumerate(pos):
        key = tuple(c[j] for j in range(3) if j != axis)
        lines.setdefault(key, []).append(p)
    tmax, hops = 0, 0
    for key, ps in lines.items():
        assert len(ps) == n
        ps.sort(key=lambda q: pos[q][axis])
        tg = [target_coord[q] for q in ps]
        assert sorted(tg) == list(range(n)), "targets are not a permutation of the line"
        r, h, ok = oets_rounds(tg)
        assert ok and r <= n
        tmax = max(tmax, r); hops += h
        for q in ps:
            c = list(pos[q]); c[axis] = target_coord[q]; pos[q] = tuple(c)
    return tmax, hops


def route(pi, n):
    """pi: dict cell -> destination cell.  Returns (total time, total hops, per-phase times)."""
    cells = sorted(pi)
    pos = list(cells); dest = [pi[c] for c in cells]
    P = len(cells)
    # phase 1: colour payloads by (source x-line, destination x-line); colour = intermediate x
    lid = lambda c: c[1] * n + c[2]
    col = colour_regular_bipartite([(lid(pos[p]), lid(dest[p])) for p in range(P)], n * n, n)
    times, hops = [], 0
    t, h = line_phase(pos, col, 0, n); times.append(t); hops += h
    # phases 2-4: inside each x-plane, route the plane permutation (y, z) -> (y', z') in three line phases
    inter_y = [None] * P
    for x in range(n):
        ps = [p for p in range(P) if pos[p][0] == x]
        assert len(ps) == n * n
        c2 = colour_regular_bipartite([(pos[p][2], dest[p][2]) for p in ps], n, n)   # source z -> dest z'
        for p, c in zip(ps, c2):
            inter_y[p] = c
    t, h = line_phase(pos, inter_y, 1, n); times.append(t); hops += h            # y-lines (fixed x, z): y -> colour
    t, h = line_phase(pos, [d[2] for d in dest], 2, n); times.append(t); hops += h  # z-lines (fixed x, y): z -> z'
    t, h = line_phase(pos, [d[1] for d in dest], 1, n); times.append(t); hops += h  # y-lines (fixed x, z'): y -> y'
    # phase 5: x-lines (fixed y', z'): x -> x'
    t, h = line_phase(pos, [d[0] for d in dest], 0, n); times.append(t); hops += h
    assert all(pos[p] == dest[p] for p in range(P)), "routing did not realise pi"
    return sum(times), hops, times


rng = np.random.default_rng(5)
print("five-phase odd-even transposition routing on the n^3 mesh (one payload per cell, <= 1 per directed edge/step)")
print(" n     N   perm        time  5n   lower bd  hops      5nN       sum dist  per-phase times")
for n in (4, 6, 8, 10, 12):
    cells = [(x, y, z) for x in range(n) for y in range(n) for z in range(n)]
    N = len(cells)
    for kind in ('random', 'random', 'antipodal'):
        if kind == 'random':
            perm = rng.permutation(N); pi = {cells[i]: cells[perm[i]] for i in range(N)}
        else:
            pi = {c: (n - 1 - c[0], n - 1 - c[1], n - 1 - c[2]) for c in cells}
        T, W, times = route(pi, n)
        dist = [sum(abs(a - b) for a, b in zip(c, pi[c])) for c in cells]
        lb = max(max(dist), -(-N // (2 * n * n)) if kind == 'antipodal' else 0)
        assert T <= 5 * n and W <= 5 * n * N
        print(f"{n:2d} {N:5d}   {kind:10s} {T:4d} {5 * n:4d}   {lb:6d}   {W:7d} {5 * n * N:9d}   {sum(dist):8d}  {times}")
print("all assertions passed: time <= 5n = 5 N^(1/3), hops <= 5nN = 5 N^(4/3), final positions = pi")

# stress test: odd and very small n, many random permutations, and structured permutations
print("stress test (odd / small n; structured permutations): max time / 5n and max hops / 5nN over all instances")
structured = {
    'antipodal': lambda c, n: (n - 1 - c[0], n - 1 - c[1], n - 1 - c[2]),
    'rotate xyz': lambda c, n: (c[1], c[2], c[0]),
    'transpose xy': lambda c, n: (c[1], c[0], c[2]),
    'x-reverse': lambda c, n: (n - 1 - c[0], c[1], c[2]),
    'shift': lambda c, n: ((c[0] + 1) % n, (c[1] + n // 2) % n, (c[2] + 1) % n),
    'bit-reverse-like': lambda c, n: ((c[0] * (n - 1)) % n if n > 1 else 0, c[2], c[1]),
}
for n, reps in ((1, 3), (2, 300), (3, 300), (5, 100), (7, 40), (9, 10)):
    cells = [(x, y, z) for x in range(n) for y in range(n) for z in range(n)]
    N = len(cells); worstT = 0; worstW = 0.0; count = 0
    for r in range(reps):
        perm = rng.permutation(N); pi = {cells[i]: cells[perm[i]] for i in range(N)}
        T, W, _ = route(pi, n); count += 1
        assert T <= 5 * n and W <= 5 * n * N
        worstT = max(worstT, T / (5 * n)); worstW = max(worstW, W / (5 * n * N))
    for name, f in structured.items():
        pi = {c: f(c, n) for c in cells}
        if len(set(pi.values())) != N:
            continue
        T, W, _ = route(pi, n); count += 1
        assert T <= 5 * n and W <= 5 * n * N
        worstT = max(worstT, T / (5 * n)); worstW = max(worstW, W / (5 * n * N))
    print(f"  n={n}: {count} permutations, max T/(5n) = {worstT:.3f}, max W/(5nN) = {worstW:.3f}")
print("stress test passed")
