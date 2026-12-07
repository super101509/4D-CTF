import numpy as np, sys, collections
lam, h, c2, gam, m = 4.0, 1.42, 3.0, 1.5, 1.0
roots = np.sort(np.roots([lam,0,-lam,-h]).real); sm, s0, sp = roots

def simulate(adj, start, T=4000.0, dt=0.01, clamp=True):
    n = len(adj)
    # adjacency lists -> padded arrays
    deg = np.array([len(a) for a in adj])
    maxd = deg.max()
    nb = np.full((n, maxd), -1)
    for i,a in enumerate(adj): nb[i,:len(a)] = a
    mask = nb >= 0
    s = np.full(n, sm); v = np.zeros(n); s[start] = sp
    tcross = np.full(n, np.inf); tcross[start] = 0.0
    parent = np.full(n, -1)
    crossed_back = 0
    t = 0.0; step = 0
    while t < T:
        sn = np.where(mask, s[np.where(mask, nb, 0)], 0.0)
        coup = c2*np.where(mask, sn - s[:,None], 0.0).sum(1)
        F = coup - lam*(s*s-1)*s + h - gam*v
        vnew = v + dt*F/m
        snew = s + dt*vnew
        if clamp: snew[start] = sp; vnew[start]=0
        newly = (s < 0) & (snew >= 0)
        for i in np.nonzero(newly)[0]:
            if np.isinf(tcross[i]):
                tcross[i] = t+dt
                flux = [(s[j]-s[i], j) for j in adj[i]]
                parent[i] = max(flux)[1]
        back = (s >= 0) & (snew < 0) & np.isfinite(tcross)
        crossed_back += back.sum()
        s, v = snew, vnew; t += dt; step += 1
        if np.isfinite(tcross).all() and (s > 0.9*sp).all(): break
    return s, tcross, parent, crossed_back, t

def check_tree(parent, tcross, start):
    n=len(parent); bad_time=0; cyc=False
    for i in range(n):
        if i==start or parent[i]<0: continue
        if not tcross[parent[i]] < tcross[i]: bad_time+=1
    # cycle check
    for i in range(n):
        seen=set(); j=i
        while j!=-1 and j!=start:
            if j in seen: cyc=True; break
            seen.add(j); j=parent[j]
    return bad_time, cyc

# (a) star junction: centre 0 with 4 arms of length 20; start at tip of arm 0
arm=20; adj=[[] for _ in range(1+4*arm)]
def add(a,b): adj[a].append(b); adj[b].append(a)
for k in range(4):
    prev=0
    for l in range(arm):
        node=1+k*arm+l; add(prev,node); prev=node
start = 1+0*arm+arm-1
s,tc,par,back,t = simulate(adj,start,T=500)
print("STAR: all crossed:", np.isfinite(tc).all(), "final min s:", s.min().round(3), "back-crossings:", back, "t_end", round(t,2))
print("  centre crossing time", tc[0], " arm tips:", [tc[1+k*arm+arm-1] for k in range(4)])
print("  tree check (bad_time, cycle):", check_tree(par,tc,start))

# (b) random perfect maze on 45x45 via DFS (cells = nodes, passages = edges)
def maze(W, seed):
    rng=np.random.default_rng(seed); adj=[[] for _ in range(W*W)]
    vis=np.zeros(W*W,bool); stack=[0]; vis[0]=True
    while stack:
        c=stack[-1]; x,y=divmod(c,W)
        nbrs=[(x+dx)*W+(y+dy) for dx,dy in((1,0),(-1,0),(0,1),(0,-1)) if 0<=x+dx<W and 0<=y+dy<W and not vis[(x+dx)*W+(y+dy)]]
        if not nbrs: stack.pop(); continue
        nx=nbrs[rng.integers(len(nbrs))]; adj[c].append(nx); adj[nx].append(c); vis[nx]=True; stack.append(nx)
    return adj
def braid(adj, W, frac, seed):
    # add extra passages to create loops / 4-way junctions
    rng=np.random.default_rng(seed+99)
    for _ in range(int(frac*W*W)):
        c=rng.integers(W*W); x,y=divmod(c,W)
        dx,dy=[(1,0),(0,1)][rng.integers(2)]
        if x+dx<W and y+dy<W:
            nx=(x+dx)*W+(y+dy)
            if nx not in adj[c]: adj[c].append(nx); adj[nx].append(c)
    return adj
def bfs(adj, s):
    d=[-1]*len(adj); d[s]=0; q=collections.deque([s])
    while q:
        u=q.popleft()
        for w in adj[u]:
            if d[w]<0: d[w]=d[u]+1; q.append(w)
    return d
for seed in range(3):
    for frac in [0.0, 0.15]:
        W=45; adj=maze(W,seed)
        if frac>0: adj=braid(adj,W,frac,seed)
        degs=collections.Counter(len(a) for a in adj)
        s,tc,par,back,t = simulate(adj,0,T=3000)
        d=bfs(adj,0)
        # path length following parent pointers from far corner
        goal=W*W-1; L=0; j=goal; ok=True
        while j!=0 and j!=-1 and L<10*W*W: j=par[j]; L+=1
        print(f"MAZE seed={seed} braid={frac}: deg-hist={dict(sorted(degs.items()))} all crossed={np.isfinite(tc).all()} back-cross={back} tree(bad,cyc)={check_tree(par,tc,0)} parent-path len={L} BFS dist={d[goal]} t_end={t:.0f}")
