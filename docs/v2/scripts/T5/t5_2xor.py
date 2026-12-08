# T5 (E21): 2-XOR satisfiability is in L and L-hard (hence L-complete under the usual weak reductions):
# [A] membership: SAT <=> no i with (i,0) ~ (i,1) in the undirected double cover (Reingold) -- vs brute force and
#     vs the holonomy criterion (every cycle has product +1);
# [B] hardness: co-USTCON <= 2-XOR: x_u + x_v = 0 on edges, x_s + x_t = 1  is SAT  <=>  s, t disconnected.
import os, sys, random, itertools
from collections import deque
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
random.seed(21)

def brute(n, cons):
    return any(all((x[i] ^ x[j]) == c for i, j, c in cons) for x in itertools.product((0, 1), repeat=n))

def double_cover_sat(n, cons):
    adj = {(i, b): [] for i in range(n) for b in (0, 1)}
    for i, j, c in cons:
        for b in (0, 1):
            adj[(i, b)].append((j, b ^ c)); adj[(j, b ^ c)].append((i, b))
    for i in range(n):
        seen = {(i, 0)}; dq = deque([(i, 0)])
        while dq:
            x = dq.popleft()
            for y in adj[x]:
                if y not in seen: seen.add(y); dq.append(y)
        if (i, 1) in seen: return False
    return True

def holonomy_sat(n, cons):
    # spanning-forest potentials; SAT iff every non-tree edge closes a cycle with product +1
    adj = {i: [] for i in range(n)}
    for i, j, c in cons: adj[i].append((j, c)); adj[j].append((i, c))
    pot = {}
    for r in range(n):
        if r in pot: continue
        pot[r] = 0; dq = deque([r])
        while dq:
            x = dq.popleft()
            for y, c in adj[x]:
                if y not in pot: pot[y] = pot[x] ^ c; dq.append(y)
    return all((pot[i] ^ pot[j]) == c for i, j, c in cons)

agree = tot = sat = 0
for trial in range(3000):
    n = random.randint(2, 9); m = random.randint(1, 14)
    cons = [(*random.sample(range(n), 2), random.randint(0, 1)) for _ in range(m)]
    b, d, h = brute(n, cons), double_cover_sat(n, cons), holonomy_sat(n, cons)
    tot += 1; agree += (b == d == h); sat += b
print(f"[A] brute force == double-cover (undirected connectivity) == holonomy criterion: {agree}/{tot} (SAT: {sat})")

ok = tot = 0
for trial in range(2000):
    n = random.randint(2, 10)
    E = [(u, v) for u in range(n) for v in range(u + 1, n) if random.random() < 0.25]
    s, t = random.sample(range(n), 2)
    adj = {u: [] for u in range(n)}
    for u, v in E: adj[u].append(v); adj[v].append(u)
    seen = {s}; dq = deque([s])
    while dq:
        x = dq.popleft()
        for y in adj[x]:
            if y not in seen: seen.add(y); dq.append(y)
    cons = [(u, v, 0) for u, v in E] + [(s, t, 1)]
    tot += 1; ok += (double_cover_sat(n, cons) == (t not in seen))
print(f"[B] co-USTCON -> 2-XOR reduction: SAT <=> s,t disconnected on {ok}/{tot} instances")
