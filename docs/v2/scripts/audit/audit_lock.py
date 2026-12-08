"""Audit of v2.0 Sec 4.1 lock inequality and constants.
R(s;Omega) := mu^-1 dE/ds along U(s)=exp(s Omega), ||Omega||_F=1, E=(mu/4)(d - sum U^4).
Claim (v2.0 4.1): R >= g(phi) := sqrt2 (cos^3 phi sin phi - phi sin^2 phi), phi=s/sqrt2.
Prints: constants, adversarial min of (R-g) and of relative margin over directions, for
phi in [0, pi/2] and outside it; forward-invariance consequences; offset bound slope."""
import os, sys
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize, brentq, minimize_scalar
rng = np.random.default_rng(20261207)

def skew(x, d):
    A = np.zeros((d, d)); iu = np.triu_indices(d, 1); A[iu] = x; return A - A.T

def R_of(s, Om):
    U = expm(s * Om)
    return -np.sum(U**3 * (Om @ U))

def g(phi):
    return np.sqrt(2) * (np.cos(phi)**3 * np.sin(phi) - phi * np.sin(phi)**2)

# ---- constants
G = lambda phi: np.sqrt(2) * g(phi)          # lock-normalised bound: eps < sqrt2 * R
res = minimize_scalar(lambda p: -G(p), bounds=(0.05, 0.7), method='bounded', options={'xatol': 1e-14})
phi_opt = res.x; eps_prov = -res.fun
phi_crit = brentq(g, 0.5, 1.0, xtol=1e-15)
print("eps_prov = %.10f at phi_opt = %.6f deg, s_opt = %.7f" % (eps_prov, np.degrees(phi_opt), np.sqrt(2) * phi_opt))
print("pi/8 bound sqrt2*g(pi/8) = %.8f" % G(np.pi / 8))
print("phi_crit = %.6f deg, s_crit = %.7f, pi/(2 sqrt2) = %.5f" % (np.degrees(phi_crit), np.sqrt(2) * phi_crit, np.pi / (2 * np.sqrt(2))))
print("slope s_opt/eps_prov = %.6f ; small-eps slope of g-bound = %.6f ; coordinate-plane small-eps worst offset slope = 1/sqrt2 = %.6f"
      % (np.sqrt(2) * phi_opt / eps_prov, 1.0 / np.sqrt(2) * 1.0, 1 / np.sqrt(2)))
# G(s)/s monotone decreasing on (0, s_opt]?  (needed for s_-(eps) <= (s_opt/eps_prov) eps)
ph = np.linspace(1e-4, phi_opt, 20001); ratio = G(ph) / (np.sqrt(2) * ph)
print("G(s)/s monotone decreasing on (0,s_opt]:", bool(np.all(np.diff(ratio) < 0)), " min ratio = %.6f (=eps_prov/s_opt %.6f)" % (ratio.min(), eps_prov / (np.sqrt(2) * phi_opt)))
# true s_- via g-bound vs linear bound at sample eps
for eps in (0.0125, 0.0166, 0.1, 0.3, 0.45, 0.4896):
    sm = np.sqrt(2) * brentq(lambda p: G(p) - eps, 1e-12, phi_opt) if eps < eps_prov else np.nan
    # coordinate plane worst-case offset: (1/2) sin 4theta = eps  -> theta = asin(2 eps)/4 (needs eps<=1/2)
    th_cp = np.arcsin(min(2 * eps, 1)) / 4
    print("  eps=%.4f: s_-(eps) from g-bound = %.6f, linear bound 1.090373*eps = %.6f, coordinate-plane worst offset = %.6f"
          % (eps, sm, 1.090373 * eps, np.sqrt(2) * th_cp))

# ---- adversarial: minimise R - g  and  (R - g)/max(g,1e-3)  over (Omega, phi), several d
def obj_abs(x, d, phi):
    Om = skew(x, d); Om /= np.linalg.norm(Om); return R_of(np.sqrt(2) * phi, Om) - g(phi)
def obj_rel(x, d, phi):
    # margin normalised by phi^5 (both R and g ~ sqrt2*phi... difference O(phi^5) on coordinate planes)
    return obj_abs(x, d, phi) / phi**5

worst_abs = np.inf; worst_rel = np.inf; where = None
for d in (2, 3, 4, 5, 6, 8):
    m = d * (d - 1) // 2
    for phi in (0.05, 0.2, np.pi / 8, 0.3775, 0.55, 0.6985, 1.0, 1.3, np.pi / 2):
        best = np.inf
        for k in range(4 if d <= 6 else 2):
            x0 = rng.standard_normal(m)
            if k == 0:   # start at a coordinate plane + noise
                x0 = np.zeros(m); x0[0] = 1.0; x0 += 0.01 * rng.standard_normal(m)
            r = minimize(obj_rel, x0, args=(d, phi), method='L-BFGS-B', options={'maxiter': 200})
            best = min(best, r.fun)
        if best < worst_rel:
            worst_rel = best; where = (d, phi)
        worst_abs = min(worst_abs, best * phi**5)
        print("  d=%2d phi=%.4f (%.2f deg): min (R-g)/phi^5 = %+.6f  -> min R-g = %+.3e" % (d, phi, np.degrees(phi), best, best * phi**5))
print("worst (R-g)/phi^5 over all = %+.6f at d,phi=%s ; worst R-g = %+.3e" % (worst_rel, str(where), worst_abs))
# coordinate-plane closed form of R-g: sqrt2 sin^2 phi (phi - sin phi cos phi)
for phi in (0.05, 0.2, np.pi / 8):
    Om = np.zeros((4, 4)); Om[1, 0] = 1 / np.sqrt(2); Om[0, 1] = -1 / np.sqrt(2)
    print("  coord plane phi=%.3f: R-g=%.3e, closed form %.3e, /phi^5=%.4f" % (phi, R_of(np.sqrt(2) * phi, Om) - g(phi),
          np.sqrt(2) * np.sin(phi)**2 * (phi - np.sin(phi) * np.cos(phi)), (R_of(np.sqrt(2) * phi, Om) - g(phi)) / phi**5))

# ---- domain beyond pi/2: does R >= g still hold?  (outline says 'unconditionally')
print("Beyond phi = pi/2 (outside proof domain):")
for d in (3, 4, 6, 8, 12):
    m = d * (d - 1) // 2
    for phi in (1.7, 2.0, 2.2, 2.5, 3.0):
        best = np.inf
        for k in range(3):
            r = minimize(obj_abs, rng.standard_normal(m), args=(d, phi), method='L-BFGS-B', options={'maxiter': 200})
            best = min(best, r.fun)
        print("  d=%2d phi=%.2f: min R-g = %+.4f (g=%.3f)" % (d, phi, best, g(phi)))
