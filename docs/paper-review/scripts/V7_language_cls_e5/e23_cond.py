import numpy as np
from scipy.optimize import brentq
lam = 4.0
def roots(h):
    return np.sort(np.roots([lam,0,-lam,-h]).real)
def cond(h, c2, D=4):
    sm,s0,sp = roots(h)
    c1 = s0 < (sp+(D-1)*sm)/D
    ss = np.linspace(sm,s0,20001)
    F = c2*(sp+(D-1)*sm-D*ss) - lam*(ss**2-1)*ss + h
    return c1, F.min()
# threshold h for condition 1
hs = np.linspace(0.01, 1.5396, 2000)
ok = [h for h in hs if cond(h,1.0)[0]]
print("cond1 holds for h >=", min(ok))
for h in [1.2, 1.3, 1.42]:
    # minimal c2 such that min F > 0
    f = lambda c2: cond(h,c2)[1]
    c2min = brentq(f, 1e-6, 10) if f(1e-6) < 0 else 0
    print(f"h={h}: cond1={cond(h,1)[0]}, minimal c2 for (5.2) = {c2min:.5f}")
