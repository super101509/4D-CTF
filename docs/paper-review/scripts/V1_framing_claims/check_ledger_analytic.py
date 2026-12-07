# Reproduce a few Table 12 / Table 3 / Table 4 numbers from closed forms stated in the paper
import itertools, numpy as np
from collections import Counter

def perm_matrix(p):
    n=len(p); P=np.zeros((n,n))
    for i,j in enumerate(p): P[j,i]=1.0   # P e_i = e_{p(i)}
    return P

def rho(p):
    P=perm_matrix(p); d=round(np.linalg.det(P))
    R=np.zeros((6,6)); R[:5,:5]=P; R[5,5]=d   # rho(sigma)=diag(P_sigma, det P_sigma)  (Thm 5.2, p27)
    return R

perms=list(itertools.permutations(range(5)))
mats={p:rho(p) for p in perms}
assert all(abs(np.linalg.det(R)-1)<1e-12 for R in mats.values())
def M(P,Q): return np.trace(P.T@Q)/6.0          # Lemma 4.1
vals=[]
for g in perms:
    for h in perms:
        if g!=h: vals.append(M(mats[g],mats[h]))
print("Lemma 4.1: max_{g!=h} M =", max(vals), " distinct values:", sorted(set(np.round(vals,6))))
# which cycle types attain the max (relative to identity)
def cycle_type(p):
    seen=set(); ct=[]
    for i in range(5):
        if i in seen: continue
        j=i; l=0
        while j not in seen: seen.add(j); j=p[j]; l+=1
        ct.append(l)
    return tuple(sorted(ct,reverse=True))
I=tuple(range(5))
byct={}
for p in perms:
    if p==I: continue
    byct.setdefault(cycle_type(p),set()).add(round(M(mats[I],mats[p]),6))
print("M(I,g) by cycle type:", byct)

# Table 3 Torture Test 1: P_C = rho((01)(23)), g_req = rho((01234)) -> M should be 0.50
def from_cycles(cycles):
    p=list(range(5))
    for c in cycles:
        for a,b in zip(c, c[1:]+c[:1]): p[a]=b
    return tuple(p)
PC=mats[from_cycles([(0,1),(2,3)])]; greq=mats[from_cycles([(0,1,2,3,4)])]
print("Torture Test 1: M(P_C,g_req) =", M(PC,greq), " ; P_C^T g_req cycle type:", cycle_type(tuple(np.argmax(PC.T@greq,axis=0)[:5])))
# R_curv = ||H - I||_F^2 for a 3-cycle holonomy
H=mats[from_cycles([(0,1,2)])]
print("R_curv for 3-cycle holonomy ||H-I||_F^2 =", np.linalg.norm(H-np.eye(6))**2, " dim ker(H-I) =", 6-np.linalg.matrix_rank(H-np.eye(6)))

# Theorem 4.5 / Table 4: uniform pi-flux lambda_1 = 4 - 2 sqrt 2 = 1.1716 (Table 4 lists 1.172)
def pi_flux_lmin(L, dh=4):
    N=L*L; K=np.zeros((N*dh,N*dh))
    idx=lambda x,y: ((x%L)*L+(y%L))
    I4=np.eye(dh)
    for x in range(L):
        for y in range(L):
            i=idx(x,y)
            for (xx,yy,U) in [(x+1,y,I4),(x,y+1,((-1)**x)*I4)]:
                j=idx(xx,yy)
                K[i*dh:(i+1)*dh,i*dh:(i+1)*dh]+=I4; K[j*dh:(j+1)*dh,j*dh:(j+1)*dh]+=I4
                K[i*dh:(i+1)*dh,j*dh:(j+1)*dh]-=U; K[j*dh:(j+1)*dh,i*dh:(i+1)*dh]-=U.T
    ev=np.linalg.eigvalsh(K)
    return ev[0], int(np.sum(np.abs(ev-ev[0])<1e-9))
for L in (8,16):
    lm,mult=pi_flux_lmin(L)
    print(f"pi-flux L={L}: lambda_min={lm:.6f} (4-2sqrt2={4-2*np.sqrt(2):.6f}), multiplicity={mult} (2*d_h=8)")
