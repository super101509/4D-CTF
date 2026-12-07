import numpy as np, itertools
from scipy.linalg import expm
rng = np.random.default_rng(1)
def skew(X): return 0.5*(X-X.T)
d=6
perms = list(itertools.permutations(range(5)))
def rho(p):
    P=np.zeros((5,5)); P[np.arange(5), p]=1  # P e_j ... any faithful convention
    M=np.zeros((6,6)); M[:5,:5]=P; M[5,5]=np.linalg.det(P); return M
RHO = np.array([rho(p) for p in perms])        # 120 x 6 x 6
# random write gates R(g) in SO(6), mildly random
R = np.array([expm(skew(rng.standard_normal((d,d)))*1.0) for _ in perms])
n=len(perms)
# superoperators as d^2 x d^2 matrices acting on vec(X) (row-major)
def TL(X): return np.mean(np.einsum('gba,bc,gcd->gad', R, X, RHO),axis=0)   # E[R^T X rho]
def TR(X): return np.mean(np.einsum('gab,bc,gdc->gad', RHO, X, R),axis=0)   # E[rho X R^T]
def supmat(T):
    cols=[]
    for k in range(d*d):
        E=np.zeros(d*d); E[k]=1; cols.append(T(E.reshape(d,d)).ravel())
    return np.array(cols).T
ML, MR = supmat(TL), supmat(TR)
nL = np.linalg.norm(ML,2); nR=np.linalg.norm(MR,2)
print("||T_L||_F->F =",nL," ||T_R||_F->F =",nR)
# spectral-norm-induced norm of T_R (2->2) estimate via random search lower bound
best=0
for _ in range(3000):
    X=expm(skew(rng.standard_normal((d,d))))  # orthogonal X has ||X||_2=1; extreme points of the spectral ball are orthogonal
    best=max(best, np.linalg.norm(TR(X),2))
print("||T_R||_2->2 (lower est. over orthogonal X) =", best)
# exact expected gradient identity (6.16) for L=3, t=2 by enumeration over g1,g3 for fixed g2
L=3; t=2; g2=17
I=np.eye(d)
acc=np.zeros((d,d))
for g1 in range(n):
    for g3 in range(n):
        U = R[g1]@R[g2]@R[g3]; Q = RHO[g1]@RHO[g2]@RHO[g3]
        Aless=R[g1]; Agt=R[g3]; Bless=RHO[g1]; Bgt=RHO[g3]
        Ge = -(1/d)*Aless.T@Bless@RHO[g2]@Bgt@Agt.T
        acc += R[g2]@skew(R[g2].T@Ge)
acc/= n*n
pred = -(1/d)*R[g2]@skew(R[g2].T@TL(I)@RHO[g2]@TR(I))
print("(6.16) enumeration vs formula, max abs err:", np.max(np.abs(acc-pred)))
# check Euclidean gradient by FD of loss 1 - tr(Q^T U)/d wrt R[g2] for one sample
g1,g3=3,99
def loss(Rmid): return 1-np.trace((RHO[g1]@RHO[g2]@RHO[g3]).T@(R[g1]@Rmid@R[g3]))/d
Om=skew(rng.standard_normal((d,d))); h=1e-6
fd=(loss(R[g2]@expm(h*Om))-loss(R[g2]@expm(-h*Om)))/(2*h)
Ge=-(1/d)*R[g1].T@RHO[g1]@RHO[g2]@RHO[g3]@R[g3].T
rg=R[g2]@skew(R[g2].T@Ge)
print("directional derivative FD vs <rgrad, U Om>:", fd, np.trace(rg.T@(R[g2]@Om)))
# Remark 6.7 check: T_L^2(I) vs (M^2)^T
M = np.mean(np.einsum('gba,gbc->gac', RHO, R),axis=0)  # E[rho^T R]
print("T_L(I) - M^T:", np.max(np.abs(TL(I)-M.T)), "  ||T_L^2(I) - (M^2)^T||_F:", np.linalg.norm(TL(TL(I))-(M@M).T))
# (6.17) chain: B=(1/sqrt d)||T_L||^{t-1}||T_R||_{2->2}^{L-t}, C=||T_L||^{t-1}||T_R||^{L-t}
for (L,t) in [(3,1),(5,1),(8,1)]:
    B=(1/np.sqrt(d))*nL**(t-1)*best**(L-t); C=nL**(t-1)*nR**(L-t)
    print(f"L={L},t={t}: B={B:.3e}  C={C:.3e}  B<=C? {B<=C}")
