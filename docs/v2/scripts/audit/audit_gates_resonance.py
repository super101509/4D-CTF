"""Audit of v2.0 Sec 4.2 Delta4 thresholds (used by the regeneration chain), Sec 5 resonance gaps,
Sec 3.1 D.3 saturation formulas, and Sec 7 anti-blur barrier formula."""
import itertools
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
import sympy as sp
rng = np.random.default_rng(7)

def skew(x, d):
    A = np.zeros((d, d)); iu = np.triu_indices(d, 1); A[iu] = x; return A - A.T

# ---------- Delta4 thresholds
for D in (0.960, 0.413):
    phi = 0.5 * np.arcsin(np.sqrt(D))
    print("Delta4<=%.3f -> phi<=%.6f deg, d_F<=sqrt2*phi=%.6f" % (D, np.degrees(phi), np.sqrt(2) * phi))
print("s_exit,conv with eps4=0: sqrt(0.413/2)=%.6f ; eps4 implied by 0.454379: %.3e" % (np.sqrt(0.413 / 2), 0.413 - 2 * 0.454379**2))
# equal-angle k-plane maximal admitted angle by Delta4<=0.96 (outline 17.23 deg for 3-plane, 14.66 deg for 4-plane)
for k in (1, 2, 3, 4):
    th = 0.5 * np.arcsin(np.sqrt(0.96 / k)); print("  equal %d-plane admitted max angle = %.3f deg, s = %.4f" % (k, np.degrees(th), np.sqrt(2 * k) * th))

# adversarial: Delta4(Q) - sin^2(2 phi) over directions, phi <= pi/4 (Lemma B.2 forward bound)
def D4(U): return U.shape[0] - np.sum(U**4)
worst = np.inf
for d in (3, 4, 6, 8):
    m = d * (d - 1) // 2
    for phi in (0.1, 0.3, 0.5, 0.65, 0.75, np.pi / 4 - 1e-3):
        f = lambda x: (lambda Om: D4(expm(np.sqrt(2) * phi * Om / np.linalg.norm(Om))))(skew(x, d)) - np.sin(2 * phi)**2
        b = min(minimize(f, rng.standard_normal(m), method='L-BFGS-B', options={'maxiter': 150}).fun for _ in range(3))
        worst = min(worst, b)
print("adversarial min Delta4 - sin^2(2phi) (phi<=pi/4, d=3..8): %+.3e" % worst)
# reverse bound Delta4 <= 2 d_F^2 adversarial (maximise ratio)
best = 0
for d in (3, 4, 6, 8):
    m = d * (d - 1) // 2
    for phi in (0.05, 0.3, 0.6, 1.0):
        f = lambda x: -(lambda Om: D4(expm(np.sqrt(2) * phi * Om / np.linalg.norm(Om))))(skew(x, d)) / (2 * (np.sqrt(2) * phi)**2)
        b = min(minimize(f, rng.standard_normal(m), method='L-BFGS-B', options={'maxiter': 150}).fun for _ in range(3))
        best = max(best, -b)
print("adversarial max Delta4/(2 d_F^2): %.6f (must be <=1)" % best)
# global entry lemma: min over phi>=45deg of Delta4; single-plane 45deg value
Om = np.zeros((4, 4)); Om[1, 0], Om[0, 1] = 1 / np.sqrt(2), -1 / np.sqrt(2)
print("single coordinate plane at exactly 45 deg: Delta4 = %.12f" % D4(expm(np.sqrt(2) * np.pi / 4 * Om)))

# ---------- resonance spectra M(P,Q)=tr(P^T Q)/d over distinct pointers
def perm(p):
    n = len(p); M = np.zeros((n, n))
    for i, j in enumerate(p): M[j, i] = 1
    return M
def sgn(p):
    s = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]: s = -s
    return s
def emb(p, d, k):
    M = np.eye(d); M[:k, :k] = perm(p); M[d - 1, d - 1] = sgn(p); return M
for d, k, lab in [(6, 5, 'rho(S5)<B6+'), (8, 5, 'rho(S5)<rho(S7)<B8+'), (8, 7, 'rho(S7)<B8+'), (16, 15, 'rho(S15)<B16+ (3-cycle/transposition values)')]:
    if k <= 7:
        els = [emb(p, d, k) for p in itertools.permutations(range(k))]
        assert all(abs(np.linalg.det(E) - 1) < 1e-9 for E in els)
        vals = sorted({round(np.trace(E) / d, 6) for E in els if not np.allclose(E, np.eye(d))})
        print(lab, ": max off-identity M =", max(vals), " values", vals)
    else:
        # character: fix(sigma) + sgn(sigma) + (d-1-k)
        print(lab, ": 3-cycle M = %.4f, transposition M = %.4f" % ((k - 3 + 1 + (d - 1 - k)) / d, (k - 2 - 1 + (d - 1 - k)) / d))
# all faithful 8-dim det+1 reps built from the listed atoms are not enumerated here; check the 3.1+ + 1- + 4+ one:
def chi_tc(p):
    fix = sum(1 for i, j in enumerate(p) if i == j); return 3 + sgn(p) + (fix - 1)
print("3*1+ + 1- + 4+ (d=8): max off-identity M =", max(chi_tc(p) / 8 for p in itertools.permutations(range(5)) if p != tuple(range(5))))
# 0.75 would need character 6 at a non-identity element: which (rep, element) gives it?
print("note: 6/8=0.75 occurs e.g. for a transposition in S7 acting on 8 coords WITHOUT parity slot (det=-1, not in SO(8))")

# ---------- D.3 saturation formulas
r, R, w0, z = sp.symbols('r R w0 z', positive=True)
Psi = R * r / sp.sqrt(R**2 + r**2)
dPsi = sp.simplify(sp.diff(Psi, r))
print("Psi'(r) =", dPsi, " ; |Psi|<R:", sp.limit(Psi, r, sp.oo))
Rz = 2**(-z) * R; wz = 4**z * w0
krad = sp.simplify(wz * dPsi.subs(R, Rz)**2)
kang = sp.simplify(wz * (Psi.subs(R, Rz) / r)**2)
claim_rad = 16**(-z) * w0 * R**6 / (4**(-z) * R**2 + r**2)**3
claim_ang = wz * Rz**2 / (Rz**2 + r**2)
print("k_rad - claim =", sp.simplify(krad - claim_rad), "; k_ang - claim =", sp.simplify(kang - claim_ang))
print("eps_max(z) = c^2 w(z) R_z^2/mu -> z-dependence:", sp.simplify(wz * Rz**2))
# linear readout needs r <~ R_z ; with O(1) vacuum norm r=1 at level z this needs R0 >~ 2^z
for Z in (5, 8, 10):
    print("  Z=%d levels: R0 needed for r/R_Z<=1 at top: %d ; eps_max scales as R0^2 -> factor %d over R0=1" % (Z, 2**Z, 4**Z))

# ---------- anti-blur barrier: E(r)=(lam/4)(r^2-1)^2 + (a/2) r^2 along softest direction
lam, a = sp.symbols('lambda a', positive=True)
rr = sp.symbols('rr', positive=True)
E = lam / 4 * (rr**2 - 1)**2 + a / 2 * rr**2
rmin2 = 1 - a / lam
barrier = sp.simplify(E.subs(rr, 0) - E.subs(rr, sp.sqrt(rmin2)))
print("Delta E_blur (a<lam) =", sp.factor(barrier), " ; equals lam/4 only if a=0")
