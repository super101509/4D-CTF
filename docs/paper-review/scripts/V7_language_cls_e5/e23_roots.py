import numpy as np
from scipy.optimize import brentq
lam, h, c2, Dmax = 4.0, 1.42, 3.0, 4
# roots of lam(s^3 - s) = h
r = np.sort(np.roots([lam, 0, -lam, -h]).real)
sm, s0, sp = r
print("spinodal threshold 2lam/(3sqrt3) =", 2*lam/(3*np.sqrt(3)))
print("s_- = %.6f, s_0 = %.6f, s_+ = %.6f" % (sm, s0, sp))
def F(D, s):
    return c2*(sp + (D-1)*sm - D*s) - lam*(s**2-1)*s + h
print("cond1: s0 < (s+ + (D-1)s-)/D :", s0, "<", (sp+(Dmax-1)*sm)/Dmax)
ss = np.linspace(sm, s0, 200001)
for D in [1,2,3,4]:
    vals = F(D, ss)
    print("D=%d  min_{[s-,s0]} F_D = %.6f" % (D, vals.min()))
for D in [1,2,3,4]:
    print("D=%d  F_D(0) = %.6f" % (D, F(D, 0.0)))
# frozen-neighbour equilibria (F_D decreasing in s)
for D in [1,2,3,4]:
    root = brentq(lambda s: F(D, s), -2, 3)
    print("D=%d frozen-neighbour equilibrium s* = %.6f   (crosses 0? %s, reaches s+? %s)" % (D, root, root>=0, abs(root-sp)<1e-6))
# derivative check
print("dF4/ds at s0:", -c2*4 - lam*(3*s0**2-1))
# FP32 version
lam32, h32, c232 = np.float32(lam), np.float32(h), np.float32(c2)
