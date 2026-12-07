"""Parameter/force scan for violations of the Theorem 5.14(iv) bound max||phi^mem|| <= r_bound
in collinear (1-D) toys with alpha^mem = 0 everywhere.
Toy B: two coarse parents A,B (each 4 boundary children) whose heads (both slots) are joined by a coarse
       horizontal link of weight wc (Theorem 3.7(3)).
Toy C: three-level pyramid: 4 parents P_k (each with 4 boundary children) under one grandparent G;
       every parent's full head vector (Slot-0 and Slot-1 heads) is a 'child' field of G's cell (3.16).
Equilibria = local minima of the energy, checked by gradient norm and Hessian."""
import numpy as np
from scipy.optimize import minimize
import itertools

eps = np.array([1., -1., -1., 1.])

def make(lam, r0, c2, w):
    def block(x, p0, p1, f):
        m = 0.25*np.sum(eps*x)
        E = np.sum(0.25*lam*(x**2-r0**2)**2 - f*x)
        E += 0.25*lam*(p0**2-r0**2)**2                     # Slot-0 Higgs; Slot-1 lambda^(1)=0, alpha=0
        E += 0.5*c2*(w/4)*np.sum((p0-x)**2) + 0.5*c2*w*(p1-m)**2
        return E
    return block

def ngrad(fun, z, h=1e-7):
    g = np.zeros_like(z)
    for i in range(len(z)):
        e = np.zeros_like(z); e[i] = h; g[i] = (fun(z+e)-fun(z-e))/(2*h)
    return g

def nhess(fun, z, h=1e-5):
    n = len(z); H = np.zeros((n, n))
    for i in range(n):
        e = np.zeros(n); e[i] = h; H[:, i] = (ngrad(fun, z+e)-ngrad(fun, z-e))/(2*h)
    return 0.5*(H+H.T)

def rbound(lam, r0, F):
    rts = np.roots([lam, 0, -lam*r0**2, -F]); return float(max(rts[np.abs(rts.imag) < 1e-9].real))

best = (0, None)
F = 1.0
for lam, r0, c2w, wc in itertools.product([0.25, 1.0, 4.0], [0.5, 1.0], [0.5, 2.0, 8.0], [10.0]):
    block = make(lam, r0, c2w, 1.0)
    rb = rbound(lam, r0, F)
    for sA in itertools.product([1., -1.], repeat=4):
        for sB in itertools.product([1., -1.], repeat=4):
            if sA[0] != 1.0: continue
            fA = F*np.array(sA); fB = F*np.array(sB)
            def E(z):
                return block(z[:4], z[4], z[5], fA) + block(z[6:10], z[10], z[11], fB) + 0.5*c2w*wc*((z[4]-z[10])**2 + (z[5]-z[11])**2)
            z0 = np.concatenate([rb*fA, [0.5, 0.0], rb*fB, [0.5, 0.0]])
            res = minimize(E, z0, method='BFGS', options={'gtol': 1e-12})
            z = res.x
            rmax = np.max(np.abs(np.concatenate([z[:4], z[6:10]])))
            if rmax/rb > best[0]:
                best = (rmax/rb, (lam, r0, c2w, wc, sA, sB, z.copy(), E))
ratio, (lam, r0, c2w, wc, sA, sB, z, E) = best
g = ngrad(E, z); H = nhess(E, z)
print(f"Toy B best: ratio max|phi|/r_bound = {ratio:.4f} at lam={lam}, r0={r0}, c2w={c2w}, wc={wc}, fA={sA}, fB={sB}")
print(f"   children A={np.round(z[:4],4)}, B={np.round(z[6:10],4)}, |grad|={np.linalg.norm(g):.1e}, min Hess eig={np.min(np.linalg.eigvalsh(H)):.4f}, r_bound={rbound(lam,r0,1.0):.4f}")

# Toy C: grandparent couples to parents' full head vectors (2 heads each: slot0 and slot1)
def toyC(lam, r0, c2w, signs):
    block = make(lam, r0, c2w, 1.0)
    # grandparent G has 4 heads: Slot-0 (2 heads, Higgs) coupling to each parent's 2-head vector,
    # Slot-1 (2 heads, lambda=0) coupling to the Haar combination of parents' 2-head vectors.
    def E(z):
        e = 0.0
        P = []
        for k in range(4):
            zz = z[6*k:6*k+6]
            e += block(zz[:4], zz[4], zz[5], signs[k])
            P.append(zz[4:6])
        P = np.array(P)                         # 4 x 2 (heads: slot0, slot1)
        g0 = z[24:26]; g1 = z[26:28]
        e += np.sum(0.25*lam*(g0**2 - r0**2)**2)
        e += 0.5*c2w*(1/4)*np.sum((g0[None, :]-P)**2)
        mG = 0.25*np.sum(eps[:, None]*P, axis=0)
        e += 0.5*c2w*np.sum((g1-mG)**2)
        return e
    return E

bestC = (0, None)
rng = np.random.default_rng(5)
for lam, r0, c2w in itertools.product([0.25, 1.0, 4.0], [0.5, 1.0], [0.5, 2.0, 8.0]):
    rb = rbound(lam, r0, F)
    for t in range(150):
        signs = [F*rng.choice([-1., 1.], 4) for _ in range(4)]
        E = toyC(lam, r0, c2w, signs)
        z0 = np.concatenate([np.concatenate([rb*s, [0.5, 0.0]]) for s in signs] + [np.array([0.5, 0.5, 0.0, 0.0])])
        res = minimize(E, z0, method='BFGS', options={'gtol': 1e-12})
        z = res.x
        ch = np.concatenate([z[6*k:6*k+4] for k in range(4)])
        rmax = np.max(np.abs(ch))
        if rmax/rb > bestC[0]:
            bestC = (rmax/rb, (lam, r0, c2w, signs, z.copy(), E))
ratio, (lam, r0, c2w, signs, z, E) = bestC
g = ngrad(E, z); H = nhess(E, z)
rP1 = [z[6*k+5] - 0.25*np.sum(eps*z[6*k:6*k+4]) for k in range(4)]
print(f"Toy C best: ratio max|phi|/r_bound = {ratio:.4f} at lam={lam}, r0={r0}, c2w={c2w}; |grad|={np.linalg.norm(g):.1e}, min Hess eig={np.min(np.linalg.eigvalsh(H)):.4f}")
print(f"   Slot-1 residuals r_P^(1) of the 4 parents: {np.round(rP1,4)}")
