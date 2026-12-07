import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from e23_sim import grid_maze, sm, s0, sp, lam, h, c2, gam
adj, st = grid_maze(45, 'perfect', 0.15, 2)
n = len(adj)
dt = 0.2; m = 1.0
I = []; J = []
for i, nb in enumerate(adj):
    for j in nb: I.append(i); J.append(j)
I = np.array(I); J = np.array(J)
f32 = np.float32
s = np.full(n, sm, dtype=f32); s[st] = sp; v = np.zeros(n, f32)
crossed = np.zeros(n, bool); crossed[st] = True; tstar = np.full(n, -1); tstar[st]=0
hist = []
for t in range(1, 2000):
    prev = s.copy()
    coup = np.zeros(n, f32); np.add.at(coup, I, f32(c2)*(prev[J]-prev[I]))
    F = -f32(lam)*(prev**3-prev) + f32(h) + coup
    v = v + f32(dt)*(F - f32(gam)*v)/f32(m)
    s = prev + f32(dt)*v
    s[st] = f32(sp); v[st] = 0
    newc = (~crossed) & (s >= 0)
    for i in np.nonzero(newc)[0]:
        if not any(crossed[j] for j in adj[i]):
            print("t=%d node %d (x=%d,y=%d) deg=%d crossed with no crossed nb; s_prev=%.4f v=%.4f; nb states prev:" % (t, i, i//45, i%45, len(adj[i]), prev[i], v[i]),
                  [(j, round(float(prev[j]),4), bool(crossed[j])) for j in adj[i]])
            # who crosses next among neighbours
            watch = i
    tstar[newc] = t
    crossed |= newc
    if crossed.all(): break
try:
    print("neighbour t* of watched node:", [(j, int(tstar[j])) for j in adj[watch]], "own t*", int(tstar[watch]))
except NameError:
    pass
