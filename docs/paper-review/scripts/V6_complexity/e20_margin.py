import numpy as np
lam, h, c2, Dmax = 4.0, 1.42, 3.0, 4
r = np.sort(np.roots([lam, 0, -lam, -h]).real)
sm, s0, sp = r
print("s_-, s_0, s_+ =", sm, s0, sp, " h < 2lam/(3sqrt3)=", 2*lam/(3*np.sqrt(3)))
print("cond1: s0 < (s_+ + (D-1)s_-)/D :", s0, "<", (sp+(Dmax-1)*sm)/Dmax, s0 < (sp+(Dmax-1)*sm)/Dmax)
s = np.linspace(sm, s0, 200001)
F = c2*(sp + (Dmax-1)*sm - Dmax*s) - lam*(s**2-1)*s + h
print("cond2 margin min_{[s-,s0]} F_Dmax(s) =", F.min())
# same static force for ANY orientation; also for degree 1..4
for D in range(1, 5):
    FD = c2*(sp + (D-1)*sm - D*s) - lam*(s**2-1)*s + h
    print(f"  degree {D}: min force = {FD.min():.4f}")
