import numpy as np, sys
from collections import deque
rng = np.random.default_rng(0)
lam, h, c2, gam = 4.0, 1.42, 3.0, 1.5
r = np.sort(np.roots([lam, 0, -lam, -h]).real); sm, s0, sp = r

def simulate(adj, start, dt=0.05, m=1.0, Tmax=200000, clamp_seed=True, dtype=np.float32, overdamped=False):
    n = len(adj)
    # build edge arrays
    I = []; J = []
    for i, nb in enumerate(adj):
        for j in nb:
            I.append(i); J.append(j)
    I = np.array(I); J = np.array(J)
    s = np.full(n, sm, dtype=dtype); s[start] = sp
    v = np.zeros(n, dtype=dtype)
    L, H, C2, G, DT = map(dtype, (lam, h, c2, gam, dt))
    tstar = np.full(n, -1, dtype=np.int64); tstar[start] = 0
    ptr = np.full(n, -1, dtype=np.int64)
    recross = 0; nocrossed_nb = 0; ptr_bad = 0
    crossed = np.zeros(n, bool); crossed[start] = True
    t = 0
    while t < Tmax:
        t += 1
        prev = s.copy()
        coup = np.zeros(n, dtype=dtype)
        np.add.at(coup, I, C2*(prev[J]-prev[I]))
        F = -L*(prev**3 - prev) + H + coup
        if overdamped:
            s = prev + DT*F/G
        else:
            v = v + DT*(F - G*v)/dtype(m)
            s = prev + DT*v
        if clamp_seed:
            s[start] = dtype(sp); v[start] = 0
        newc = (~crossed) & (s >= 0)
        # re-crossing check: crossed nodes that dropped below 0
        recross += int(np.sum(crossed & (s < 0)))
        for i in np.nonzero(newc)[0]:
            nb = adj[i]
            flux = [prev[j]-prev[i] for j in nb]
            d = nb[int(np.argmax(flux))]
            ptr[i] = d
            tstar[i] = t
            if not any(crossed[j] for j in nb):
                nocrossed_nb += 1
            if not crossed[d]:
                ptr_bad += 1
        crossed |= newc
        if crossed.all():
            break
    return dict(t=t, all_crossed=bool(crossed.all()), ncrossed=int(crossed.sum()), n=n,
                recross_events=recross, crossed_without_crossed_nb=nocrossed_nb,
                ptr_to_uncrossed=ptr_bad, tstar=tstar, ptr=ptr, s=s)

def check_tree(res, start):
    ptr, n = res['ptr'], res['n']
    ok = 0; cyc = 0
    for i in range(n):
        if res['tstar'][i] < 0: continue
        seen=set(); x=i
        while x != start and x not in seen and x >= 0:
            seen.add(x); x = ptr[x]
        if x == start: ok += 1
        else: cyc += 1
    return ok, cyc

def plus_graph(arm=10, lead=10):
    # lead corridor 0..lead-1 to junction J, then 3 arms
    adj = []
    def add(): adj.append([]); return len(adj)-1
    def link(a,b): adj[a].append(b); adj[b].append(a)
    nodes = [add() for _ in range(lead)]
    for a,b in zip(nodes, nodes[1:]): link(a,b)
    Jn = add(); link(nodes[-1], Jn)
    ends = []
    for k in range(3):
        prev = Jn
        for _ in range(arm):
            x = add(); link(prev, x); prev = x
        ends.append(prev)
    return adj, 0, Jn

def grid_maze(L, kind='perfect', extra=0.0, seed=0):
    rng = np.random.default_rng(seed)
    idx = lambda x,y: x*L+y
    adj = [set() for _ in range(L*L)]
    if kind == 'open':
        for x in range(L):
            for y in range(L):
                if x+1<L: adj[idx(x,y)].add(idx(x+1,y)); adj[idx(x+1,y)].add(idx(x,y))
                if y+1<L: adj[idx(x,y)].add(idx(x,y+1)); adj[idx(x,y+1)].add(idx(x,y))
    elif kind == 'serpentine':
        order = []
        for x in range(L):
            ys = range(L) if x%2==0 else range(L-1,-1,-1)
            order += [idx(x,y) for y in ys]
        for a,b in zip(order, order[1:]): adj[a].add(b); adj[b].add(a)
    else:  # randomized DFS perfect maze, plus 'extra' fraction of removed walls (loops)
        vis = np.zeros(L*L,bool); stack=[(0,0)]; vis[0]=True
        while stack:
            x,y = stack[-1]
            nbs = [(x+dx,y+dy) for dx,dy in ((1,0),(-1,0),(0,1),(0,-1)) if 0<=x+dx<L and 0<=y+dy<L and not vis[idx(x+dx,y+dy)]]
            if not nbs: stack.pop(); continue
            nx,ny = nbs[rng.integers(len(nbs))]
            adj[idx(x,y)].add(idx(nx,ny)); adj[idx(nx,ny)].add(idx(x,y)); vis[idx(nx,ny)]=True
            stack.append((nx,ny))
        if extra>0:
            for x in range(L):
                for y in range(L):
                    for dx,dy in ((1,0),(0,1)):
                        if x+dx<L and y+dy<L and rng.random()<extra:
                            a,b=idx(x,y),idx(x+dx,y+dy); adj[a].add(b); adj[b].add(a)
    return [sorted(a) for a in adj], 0

if __name__ == '__main__':
    print("roots", sm, s0, sp)
    for od in [False, True]:
        adj, st, Jn = plus_graph()
        res = simulate(adj, st, overdamped=od)
        deg = [len(a) for a in adj]
        print("PLUS overdamped=%s:"%od, {k:res[k] for k in ['t','all_crossed','ncrossed','n','recross_events','crossed_without_crossed_nb','ptr_to_uncrossed']}, "tree ok/cyc", check_tree(res, st))
