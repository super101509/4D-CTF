import numpy as np
from scipy.linalg import expm
rng = np.random.default_rng(0)
def skew(X): return 0.5*(X-X.T)
def sym(X): return 0.5*(X+X.T)
d=6
# --- Prop 6.1: Hessian formula vs covariant finite differences, f(U)= sum_ab U_ab^4 * c + tr(A^T U) + quadratic
A = rng.standard_normal((d,d)); C = rng.standard_normal((d,d))
def f(U): return np.sum(U**4)*0.3 + np.trace(A.T@U) + 0.5*np.sum((C*U)**2)
def egrad(U): return 1.2*U**3 + A + (C**2)*U
def ehessdir(U, Xi): return 3.6*(U**2)*Xi + (C**2)*Xi
def rgrad(U): return U@skew(U.T@egrad(U))
def rhess(U, Om):
    B=egrad(U); S=sym(U.T@B)
    return U@skew(U.T@ehessdir(U,U@Om)) - 0.5*U@(Om@S+S@Om)
U = expm(skew(rng.standard_normal((d,d))))
Om = skew(rng.standard_normal((d,d)))
# covariant FD: Hess[U Om] = d/dt P_U( grad f(U exp(t Om)) transported ) ; for embedded submanifold use projection of ambient derivative
h=1e-5
Vp = rgrad(U@expm(h*Om)); Vm = rgrad(U@expm(-h*Om))
amb = (Vp-Vm)/(2*h)
proj = U@skew(U.T@amb)
print("Prop6.1 Hessian formula vs projected FD, max abs err:", np.max(np.abs(proj - rhess(U,Om))))
# check symmetry of rhess
Om2 = skew(rng.standard_normal((d,d)))
print("Hessian self-adjointness:", np.trace((U@Om2).T@rhess(U,Om)) - np.trace((U@Om).T@rhess(U,Om2)))
# --- ell4 Hessian at signed permutation = mu Id
mu=8.0
def E4(U): return mu/4*(d-np.sum(U**4))
perm = rng.permutation(d); P=np.zeros((d,d)); P[np.arange(d),perm]=rng.choice([-1,1],size=d)
if np.linalg.det(P)<0: P[0]*=-1
B=-mu*P**3; S=sym(P.T@B)
H = P@skew(P.T@(-3*mu*(P**2)*(P@Om))) - 0.5*P@(Om@S+S@Om)
print("ell4 Hessian at P minus mu*P*Om:", np.max(np.abs(H-mu*P@Om)))
# --- convexity radius of ell4 along a coordinate-plane geodesic
th = np.linspace(0,np.pi/4,9)
for t in th:
    K=np.zeros((d,d)); K[0,1]=-1;K[1,0]=1
    # second derivative wrt theta numerically
    g=lambda s: E4(expm(s*K))
    e=1e-4; dd=(g(t+e)-2*g(t)+g(t-e))/e**2
    print(f"theta={np.degrees(t):6.2f} deg  V''(theta)={dd: .4f}  (2mu cos4theta={2*mu*np.cos(4*t): .4f})")
# --- Frobenius distance for single-plane rotation angle
for ang in [np.pi/8, np.pi/4]:
    K=np.zeros((d,d)); K[0,1]=-1;K[1,0]=1
    R=expm(ang*K)
    print(f"single-plane angle {np.degrees(ang):.1f} deg: ||R-I||_F={np.linalg.norm(R-np.eye(d)):.4f}; 2 sin(pi/8)={2*np.sin(np.pi/8):.4f}; Frobenius geodesic length={np.sqrt(2)*ang:.4f}")
