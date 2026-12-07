import os
import numpy as np, sys, io, contextlib, json
from multiprocessing import Pool
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
with contextlib.redirect_stdout(io.StringIO()):
    from e20_window import run_full
    from e20_regimes2 import margin
def chain(start_node, first_new, L):
    edges = []; prev = start_node
    for k in range(L):
        edges.append((prev, first_new + k)); prev = first_new + k
    return edges, prev
def t_neg(h, c2, kap, T):
    s, _, s0 = run_full(13, [(0,1),(1,2)] + [(k+1, k) for k in range(2, 12)], 0, kap, c2, h, T); return bool(s[12] <= s0 and s[3] <= s0)
def t_pos(h, c2, kap, T):
    s, _, s0 = run_full(13, [(i, i+1) for i in range(12)], 0, kap, c2, h, T); return bool(s[12] > s0)
def t_fo3(h, c2, kap, T):
    E = [(0,1),(1,2)]; e1, eB = chain(2, 3, 6); e2, eC = chain(2, 9, 6); E += e1 + e2
    s, _, s0 = run_full(15, E, 0, kap, c2, h, T); return bool(s[eB] > s0 and s[eC] > s0)
def t_fi3(h, c2, kap, T):
    E = [(0,1),(1,2),(3,2)]; e, en = chain(2, 4, 6); E += e
    s, _, s0 = run_full(10, E, 0, kap, c2, h, T); return bool(s[en] > s0 and s[3] <= s0)
def t_fo4(h, c2, kap, T):
    E = [(0,1),(1,2)]; nn = 3; ends = []
    for b in range(3):
        e, en = chain(2, nn, 5); E += e; ends.append(en); nn += 5
    s, _, s0 = run_full(nn, E, 0, kap, c2, h, T); return bool(all(s[x] > s0 for x in ends))
TESTS = [("NEGchain", t_neg), ("POSchain", t_pos), ("fanout3", t_fo3), ("fanin3", t_fi3), ("fanout4", t_fo4)]
def suite(args):
    h, c2, kap = args
    for name, fn in TESTS:
        if not fn(h, c2, kap, 300.0):
            return (h, c2, kap, name)     # first failing test
    return (h, c2, kap, "PASS_ALL")
if __name__ == "__main__":
    pts = []
    for h in [0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.42]:
        c2grid = [c for c in np.round(np.arange(0.05, 4.01, 0.05), 3) if -1.6 <= margin(c, h, 4) <= 0.4]
        for c2 in c2grid:
            for kap in [0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0]:
                pts.append((h, float(c2), kap))
    print("points:", len(pts), flush=True)
    res = []
    with Pool(4) as p:
        for r in p.imap_unordered(suite, pts, chunksize=2):
            res.append(r)
            if r[3] == "PASS_ALL": print("PASS_ALL:", r, flush=True)
            if len(res) % 200 == 0: print("progress", len(res), Counter(x[3] for x in res).most_common(), flush=True)
    json.dump(res, open("e20_search_fast_results.json", "w"))
    print("DONE first-failure counts:", Counter(x[3] for x in res).most_common(), flush=True)
