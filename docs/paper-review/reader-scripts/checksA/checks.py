import numpy as np, itertools, math
# 1. log-det anchor vs trace log-barrier peak torque angles
cU=1.1
print("log-det per-plane peak angle (deg):", math.degrees(math.acos(-1/cU)))
for dc in [2,4,6,8,16]:
    A=(cU+1)*dc-2      # scalar trace barrier -ln(cU*dc + tr M), single-plane rotation: tr M = dc-2+2cos th
    th=math.degrees(math.acos(-2/A))
    # numeric check by grid maximization of torque sin(th)/(A+2cos th)
    g=np.linspace(0,np.pi,2000001); tq=2*np.sin(g)/(A+2*np.cos(g))
    print(f"d_c={dc}: trace-barrier peak torque angle = {th:.2f} deg (grid {math.degrees(g[tq.argmax()]):.2f})")
# 2. S5 -> SO(6) via perm rep (+) sign; resonance M = tr(P^T Q)/6
def perm_matrix(p):
    n=len(p); P=np.zeros((n,n))
    for i,j in enumerate(p): P[j,i]=1
    return P
def sign(p):
    s=1; p=list(p)
    for i in range(len(p)):
        while p[i]!=i:
            j=p[i]; p[i],p[j]=p[j],p[i]; s=-s
    return s
els=[]
for p in itertools.permutations(range(5)):
    R=np.zeros((6,6)); R[:5,:5]=perm_matrix(p); R[5,5]=sign(p); els.append(R)
dets=[round(np.linalg.det(R)) for R in els]
print("all det=+1:", all(d==1 for d in dets), " #elements", len(els))
mx=max(np.trace(g.T@h)/6 for g in els for h in els if not np.allclose(g,h))
print("max off-diagonal resonance:", mx, " gap:", 1-mx)
# 3. variance reduction ratios from Table 10
print("score-cov var red:", (2.0623/0.0865)**2, " RB var red:", (2.0623/0.5125)**2, " Kendall-Cranston:", (2.0623/2.1340)**2)
print("zero-T target:", -(8/0.70)*0.544*0.456, " ratio:", -2.034/-2.835)
print("score-cov bias in SE units (30 trials):", 0.0261/(0.0865/np.sqrt(30)))
# 4. pi-flux bottom
print("pi-flux lambda1:", 4-2*np.sqrt(2))
# 5. Higgs blur barrier
lam=2.0; lmin=0.3
r2=1-lmin/lam; V=lambda r2: lam/4*(r2-1)**2+0.5*lmin*r2
print("dE numeric:", V(0)-V(r2), " formula:", (lam-lmin)**2/(4*lam))
# 6. volume bound
for X0,Y0 in [(16,16),(64,64),(45,45),(100,37)]:
    L=max(X0,Y0); Z=math.ceil(math.log2(L))+1
    V=sum(math.ceil(X0/2**z)*math.ceil(Y0/2**z) for z in range(Z))
    print(X0,Y0,"V=",V," 4N/3=",4*X0*Y0/3, " Z=",Z)
# 7. VLSI crossover N^{4/3} d0 dh vs N^2 d0
dh=8; print("crossover N ~ dh^{3/2} =", dh**1.5)
# 8. Table 12 row 6 W speedups: speedup = ln(rho_bare)/ln(rho_W)? check with Table 4 values
rb=(1-0.14*0.01)**4
for rw in [0.447,0.540,0.565,0.570]:
    print("rho_W",rw," speedup ln(rw)/ln(rb)=", math.log(rw)/math.log(rb))
