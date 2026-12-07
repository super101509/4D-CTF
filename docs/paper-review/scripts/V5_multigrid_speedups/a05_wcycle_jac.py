import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys
from pf import *
from a05_wcycle import build_hierarchy, blockqr_P
rho_bare=(1-OMEGA*MU)**4
def make_cycle(As, Ps, lu, wJ):
    Dinv=[1.0/A.diagonal() for A in As]
    def cyc(z,b,x):
        A=As[z]
        if z==len(As)-1: return lu.solve(b)
        sm=(lambda x: x+OMEGA*(b-A@x)) if z==0 else (lambda x: x+wJ*Dinv[z]*(b-A@x))
        x=sm(sm(x)); r=b-A@x; rc=Ps[z].T@r; ec=np.zeros_like(rc)
        for _ in range(2 if z+1<len(As)-1 else 1): ec=cyc(z+1,rc,ec)
        x=x+Ps[z]@ec; return sm(sm(x))
    return cyc
def rho(As,Ps,lu,n,wJ,iters=400):
    cyc=make_cycle(As,Ps,lu,wJ); A=As[0]; e=np.random.default_rng(0).standard_normal(n); rq=None
    for k in range(iters):
        en=-cyc(0,np.zeros(n),-e); q=(en@(A@e))/(e@(A@e)); e=en/np.sqrt(en@(A@en))
        if rq is not None and abs(q-rq)<1e-10: break
        rq=q
    return q
for L in [8,16,32]:
    K,U=build_K0(L,4,None); n=K.shape[0]; A0=(K+(MU-LAM1)*sp.identity(n)).tocsr()
    w,G=spla.eigsh(A0,k=8,sigma=0.0,which='LM'); X=G@np.random.default_rng(1).standard_normal((8,8))
    As,Ps,lu=build_hierarchy(L,A0,X)
    out=[]
    for wJ in [0.14*2.8284, 0.5, 0.7]:
        r=rho(As,Ps,lu,n,wJ); out.append(f"wJ={wJ:.3f}: rho_W={r:.4f} ({np.log(r)/np.log(rho_bare):.1f}x)")
    print(f"L={L}: coarse diag range lvl1 [{As[1].diagonal().min():.3f},{As[1].diagonal().max():.3f}] | "+" | ".join(out), flush=True)
