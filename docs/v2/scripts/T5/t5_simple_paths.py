# T5: simple paths with a group constraint.
# [A] UNDIRECTED, inverse labels, scaling group Z_2^n (a subgroup of B_{n+1}^+): Hamiltonian s-t path in G
#     <=> simple s'-t'' path with XOR label = all-ones in the split graph G'  (NP-hardness when the group scales)
# [B] DIRECTED, fixed group Z_2: simple s-t path through m  <=>  simple s-t path with label 1 when the arcs
#     leaving m carry 1 (the v1.1 Thm 5.4(iii) gadget, here with Z_2 instead of S_5)
# [C] DIRECTED even simple path (all labels 1, target 0) vs brute force (LaPaugh-Papadimitriou 1984: NP-complete);
#     UNDIRECTED even simple path is polynomial (same paper) -- we only record agreement of the label formulation.
import os, sys, random, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
random.seed(3)

def simple_paths(adj, s, t, limit=2_000_000):
    """enumerate simple s-t paths (as vertex lists) by DFS"""
    out, stack = [], [(s, [s], {s})]
    while stack:
        v, path, used = stack.pop()
        if v == t: out.append(path); continue
        for w in adj.get(v, ()):
            if w not in used: stack.append((w, path + [w], used | {w}))
        if len(out) > limit: break
    return out

print("[A] undirected Hamiltonian s-t path <=> Z_2^n-labelled simple path in the split graph")
agree = tot = pos = 0
for trial in range(400):
    n = random.randint(3, 7); p = random.uniform(0.3, 0.8)
    E = [(u, v) for u in range(n) for v in range(u + 1, n) if random.random() < p]
    adj = {u: set() for u in range(n)}
    for u, v in E: adj[u].add(v); adj[v].add(u)
    s, t = random.sample(range(n), 2)
    ham = any(perm[0] == s and perm[-1] == t and all(perm[i + 1] in adj[perm[i]] for i in range(n - 1))
              for perm in itertools.permutations(range(n)))
    # split graph: v' = (v,0), v'' = (v,1); internal {v',v''} label e_v; external {u'',v'},{v'',u'} label 0
    adj2, lab = {}, {}
    def add(a, b, g):
        adj2.setdefault(a, set()).add(b); adj2.setdefault(b, set()).add(a); lab[(a, b)] = lab[(b, a)] = g
    for v in range(n): add((v, 0), (v, 1), 1 << v)
    for u, v in E: add((u, 1), (v, 0), 0); add((v, 1), (u, 0), 0)
    target = (1 << n) - 1
    found = False
    for path in simple_paths(adj2, (s, 0), (t, 1)):
        x = 0
        for a, b in zip(path, path[1:]): x ^= lab[(a, b)]
        if x == target: found = True; break
    tot += 1; agree += (found == ham); pos += ham
print(f"  agree {agree}/{tot} (Hamiltonian instances: {pos})")

print("[B] directed: path-through-m  <=>  Z_2-labelled simple path with label 1 (arcs leaving m labelled 1)")
agree = tot = pos = 0
for trial in range(600):
    n = random.randint(4, 9)
    arcs = [(a, b) for a in range(n) for b in range(n) if a != b and random.random() < 0.3]
    adj = {}
    for a, b in arcs: adj.setdefault(a, []).append(b)
    s, m, t = random.sample(range(n), 3)
    paths = simple_paths(adj, s, t)
    through = any(m in P for P in paths)
    labelled = any(sum(1 for a, b in zip(P, P[1:]) if a == m) % 2 == 1 for P in paths)
    tot += 1; agree += (through == labelled); pos += through
print(f"  agree {agree}/{tot} (instances with a path through m: {pos})")

print("[C] directed even simple path as a Z_2 label constraint (all arcs labelled 1, target 0)")
agree = tot = pos = 0
for trial in range(600):
    n = random.randint(3, 9)
    arcs = [(a, b) for a in range(n) for b in range(n) if a != b and random.random() < 0.3]
    adj = {}
    for a, b in arcs: adj.setdefault(a, []).append(b)
    s, t = random.sample(range(n), 2)
    paths = simple_paths(adj, s, t)
    even_len = any((len(P) - 1) % 2 == 0 for P in paths)
    lab0 = any(sum(1 for _ in zip(P, P[1:])) % 2 == 0 for P in paths)
    tot += 1; agree += (even_len == lab0); pos += even_len
print(f"  agree {agree}/{tot} (instances with an even simple path: {pos})")
# walks vs simple paths: an even WALK exists far more often (walks are in NL/L; simple paths are NP-hard)
diff = 0
for trial in range(300):
    n = random.randint(3, 9)
    arcs = [(a, b) for a in range(n) for b in range(n) if a != b and random.random() < 0.3]
    adj = {}
    for a, b in arcs: adj.setdefault(a, []).append(b)
    s, t = random.sample(range(n), 2)
    seen = {(s, 0)}; st = [(s, 0)]
    while st:
        v, par = st.pop()
        for w in adj.get(v, ()):
            y = (w, par ^ 1)
            if y not in seen: seen.add(y); st.append(y)
    walk_even = (t, 0) in seen
    path_even = any((len(P) - 1) % 2 == 0 for P in simple_paths(adj, s, t))
    diff += (walk_even != path_even)
print(f"  even walk exists but no even simple path in {diff}/300 random digraphs (walk and path problems differ)")
