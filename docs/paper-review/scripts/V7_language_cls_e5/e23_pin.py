import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from e23_sim import grid_maze, plus_graph
def sim(adj, start, lam, h, c2, gam=1.5, dt=0.05, m=1.0, Tmax=200000, dtype=np.float64, overdamped=False):
    sm,s0,sp = np.sort(np.roots([lam,0,-lam,-h]).real)
    n=len(adj); I=[];J=[]
    for i,nb in enumerate(adj):
        for j in nb: I.append(i); J.append(j)
    I=np.array(I);J=np.array(J)
    s=np.full(n,sm,dtype); s[start]=sp; v=np.zeros(n,dtype)
    crossed=np.zeros(n,bool); crossed[start]=True
    last_change=0
    for t in range(1,Tmax):
        prev=s.copy(); coup=np.zeros(n,dtype); np.add.at(coup,I,c2*(prev[J]-prev[I]))
        F=-lam*(prev**3-prev)+h+coup
        if overdamped: s=prev+dt*F/gam
        else:
            v=v+dt*(F-gam*v)/m; s=prev+dt*v
        s[start]=sp; v[start]=0
        newc=(~crossed)&(s>=0)
        if newc.any(): last_change=t
        crossed|=newc
        if crossed.all(): return True, t, int(crossed.sum()), n, s
        if t-last_change>20000: break
    return False, t, int(crossed.sum()), n, s
chain=[[1]]+[[i-1,i+1] for i in range(1,39)]+[[38]]
for (h,c2) in [(1.42,3.0),(1.42,0.1),(1.42,0.2),(1.3,0.25),(1.2,0.45),(1.2,0.6)]:
    for name,(adj,st) in [('chain',(chain,0)),('plus',plus_graph()[:2]),('open45',grid_maze(45,'open'))]:
        for od in [False, True]:
            ok,t,nc,n,s=sim(adj,st,4.0,h,c2,overdamped=od)
            print(f"h={h} c2={c2} {name:7s} overdamped={od}: propagated_all={ok} crossed={nc}/{n} steps={t}")
