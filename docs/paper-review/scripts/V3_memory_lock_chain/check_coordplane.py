"""Coordinate-plane lock (Thm 3.14, rendered item 3): E'(theta)/mu = 0.5 sin(4 theta) - eps sin(psi - theta).
(a) critical eps (saddle-node of the well containing theta=0) minimised over psi; (b) number of equilibria
in (-pi/8, pi/8) for eps < 1/2 (paper claims a unique locked equilibrium); (c) eps_perp."""
import numpy as np
from scipy.optimize import brentq
th = np.linspace(-np.pi/4, np.pi/4, 200001)
def crit_eps(psi):
    # largest eps for which the equilibrium branch continued from theta=0 exists: track branch
    lo, hi = 0.0, 2.0
    for _ in range(60):
        e = 0.5*(lo+hi)
        g = 0.5*np.sin(4*th) - e*np.sin(psi - th)
        # does a zero exist on the connected interval around 0 where branch lives? use continuation:
        # the branch from theta=0 persists iff g has a sign change in (-pi/4, pi/4) adjacent to the zero nearest 0
        s = np.sign(g); idx = np.where(np.diff(s) != 0)[0]
        ok = len(idx) > 0 and np.min(np.abs(th[idx])) < np.pi/4 - 1e-3
        if ok: lo = e
        else: hi = e
    return lo
# saddle-node condition: g=0, g'=0 -> eps^2 = sin^2(4t)/4 + 4cos^2(4t) >= 1/4 with equality at t=pi/8
t = np.linspace(-np.pi/4, np.pi/4, 100001)
eps_sn = np.sqrt(np.sin(4*t)**2/4 + 4*np.cos(4*t)**2)
print("min over theta of saddle-node eps:", eps_sn.min(), "at theta(deg) =", np.degrees(t[np.argmin(eps_sn)]))
# (b) count equilibria in (-pi/8, pi/8) for eps<1/2 across psi
th8 = np.linspace(-np.pi/8, np.pi/8, 400001)
maxcount = 0; where = None
for e in [0.1, 0.3, 0.45, 0.49, 0.499]:
    for psi in np.linspace(0, 2*np.pi, 2001):
        g = 0.5*np.sin(4*th8) - e*np.sin(psi - th8)
        c = np.count_nonzero(np.diff(np.sign(g)) != 0)
        if c > maxcount: maxcount, where = c, (e, psi)
print("max number of equilibria inside |theta|<pi/8 for eps<1/2:", maxcount, "example (eps, psi_deg):", (where[0], np.degrees(where[1])) if where else None)
# (c) eps_perp
s = 1/np.sqrt(6); print("eps_perp numeric:", 2*s - 4*s**3, " 2sqrt6/9 =", 2*np.sqrt(6)/9)
# worst orientation psi*=5pi/8: equilibrium exists for eps=0.499, not for 0.501 within the well?
for e in [0.499, 0.501]:
    g = 0.5*np.sin(4*th8) - e*np.sin(5*np.pi/8 - th8)
    print(f"psi*=5pi/8, eps={e}: equilibria inside |theta|<pi/8 -> {np.count_nonzero(np.diff(np.sign(g)) != 0)}; g(pi/8)={g[-1]:+.4f}")
