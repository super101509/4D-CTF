import numpy as np
rng=np.random.default_rng(2)
# Theorem 6.5: scalar (gauge-trivialized) tree waveguide: phi'' + (gamma I - G) phi' + (alpha I + c^2 L) phi = 0
V=4  # 3-hop path (tree)
W=np.zeros((V,V))
for i in range(V-1): W[i,i+1]=W[i+1,i]=rng.uniform(0.5,1.5)
Lw=np.diag(W.sum(1))-W
alpha=1.0; gam=2*np.sqrt(alpha); c2=1.0
for kap in [0.0,0.3,1.0,3.0]:
    G=np.zeros((V,V))
    for i in range(V-1): k=kap*rng.uniform(0.5,1.5); G[i,i+1]=k; G[i+1,i]=-k
    A=np.block([[np.zeros((V,V)),np.eye(V)],[-(alpha*np.eye(V)+c2*Lw), -(gam*np.eye(V)-G)]])
    mu,vecs=np.linalg.eig(A)
    # per-eigenpair bound check: Re mu <= -sqrt(alpha)(1-|wG|/sqrt(wG^2+4wL^2))
    worst=-1e9; viol=0
    for j in range(2*V):
        u=vecs[:V,j]; u=u/np.linalg.norm(u)
        wL2=c2*np.real(np.conj(u)@Lw@u); wG=np.real(-1j*np.conj(u)@G@u)
        bound=-np.sqrt(alpha)*(1-abs(wG)/np.sqrt(wG**2+4*wL2)) if wL2>1e-14 else -np.sqrt(alpha)
        if mu[j].real>bound+1e-9: viol+=1
        worst=max(worst,mu[j].real)
    print(f"kappa={kap}: spectral abscissa={worst:.5f} (-sqrt(alpha)={-np.sqrt(alpha)}), bound violations={viol}, G@1 row sums nonzero? {np.any(np.abs(G.sum(1))>1e-12)}")
# Theorem 6.2 R1 numbers
cU=1.1; muU=2.4
print("theta* =",np.degrees(np.arccos(-1/cU)), " lambda_gauge=",muU/(2*(cU+1)))
# Theorem 6.8 FP32 T_rev constant
for eps in [2**-23, 2**-24]:
    print("ln(1e-3/eps) =", np.log(1e-3/eps), "eps=",eps)
