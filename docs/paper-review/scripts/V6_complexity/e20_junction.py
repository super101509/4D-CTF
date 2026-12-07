import os
import numpy as np, sys, io, contextlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
with contextlib.redirect_stdout(io.StringIO()):
    from e20_window import run_full
def chain(start_node, first_new, L):
    # directed chain start_node -> first_new -> ... (L new nodes); returns edges, last node
    edges = []; prev = start_node
    for k in range(L):
        edges.append((prev, first_new + k)); prev = first_new + k
    return edges, prev
for (h, c2, kappa) in [(0.4, 0.95, 2.0), (0.4, 1.05, 2.0), (0.4, 1.15, 1.0)]:
    # fan-out (degree-3 node a): s->1->a ; a->chainB(6) ; a->chainC(6)
    E = [(0,1),(1,2)]; e1, endB = chain(2, 3, 6); e2, endC = chain(2, 9, 6); E += e1 + e2; n = 15
    s, _, s0 = run_full(n, E, 0, kappa, c2, h, 1500.0)
    print(f"h={h} c2={c2} kappa={kappa} | fan-out deg-3: #excited={int((s>s0).sum())}/{n}, branch ends excited: {int(s[endB]>s0)},{int(s[endC]>s0)}")
    # fan-out degree-4: s->1->a ; a->3 chains
    E = [(0,1),(1,2)]; nn = 3; ends = []
    for b in range(3):
        e, en = chain(2, nn, 5); E += e; ends.append(en); nn += 5
    s, _, s0 = run_full(nn, E, 0, kappa, c2, h, 1500.0)
    print(f"      fan-out deg-4: #excited={int((s>s0).sum())}/{nn}, branch ends: {[int(s[x]>s0) for x in ends]}")
    # fan-in: s->1->y, x2->y (x2 is a dead-end source, NOT reachable), y->chain(6)
    E = [(0,1),(1,2),(3,2)]; e, en = chain(2, 4, 6); E += e; n = 10
    s, _, s0 = run_full(n, E, 0, kappa, c2, h, 1500.0)
    print(f"      fan-in deg-3: y excited={int(s[2]>s0)}, downstream end excited={int(s[en]>s0)}, unreachable x2 excited={int(s[3]>s0)}")
