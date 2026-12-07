import numpy as np, math
# --- Theorem 5.6 parameters
lam, h, c2 = 4.0, 1.42, 3.0
roots = np.sort(np.roots([lam, 0, -lam, -h]).real)
sm, s0, sp = roots
print("spinodal threshold 2lam/(3sqrt3) =", 2*lam/(3*math.sqrt(3)))
print("roots s- s0 s+ =", sm, s0, sp)
D = 4
print("cond1: s0 < (s+ + 3 s-)/4 ?", s0, (sp+(D-1)*sm)/D, s0 < (sp+(D-1)*sm)/D)
F = lambda s, D=4: c2*(sp+(D-1)*sm-D*s) - lam*(s*s-1)*s + h
ss = np.linspace(sm, s0, 200001)
print("margin min_{[s-,s0]} F_4 =", F(ss).min(), "at s=", ss[F(ss).argmin()])
for Dd in [1,2,3,4]:
    print(f"F_{Dd}(s0)={F(s0,Dd):.4f}  F_{Dd}(0)={F(0.0,Dd):.4f}")
# frozen-neighbour equilibrium for D=4 above s0
from scipy.optimize import brentq
try:
    r = brentq(lambda s: F(s,4), s0, sp)
    print("frozen-neighbour equilibrium for Delta=4 at s=", r)
except Exception as e:
    print("no root", e)
V = lambda s: lam/4*(s*s-1)**2 - h*s
print("V(s-),V(s0),V(s+)", V(sm), V(s0), V(sp))
# --- Prop 5.5
for a in [0.05, 0.5]:
    r = 0.5*(2+a-math.sqrt(a*a+4*a))
    print("alpha",a,"r",r,"log10 r^1056 =",1056*math.log10(r))
print("FP32 min subnormal", np.finfo(np.float32).smallest_subnormal, "FP64 min normal", np.finfo(np.float64).tiny, "FP64 min subnormal", np.finfo(np.float64).smallest_subnormal)
print("1.26e-318 in float64:", np.float64(10**-317.9))
# --- Babcock IMD3 count at centre
for M in [12, 51, 101, 201]:
    k = (M-1)//2
    cnt_ord = 0; cnt_unord = 0; two_tone = 0
    for p in range(M):
        for q in range(M):
            r = p+q-k
            if 0 <= r < M and r != p and r != q:
                if p != q:
                    cnt_ord += 1
                    if p < q: cnt_unord += 1
                else:
                    two_tone += 1
    print(f"M={M}: ordered p!=q triples={cnt_ord} ({cnt_ord/M**2:.3f} M^2), unordered={cnt_unord} ({cnt_unord/M**2:.3f} M^2), two-tone 2wp-wr={two_tone}")
# --- Mian-Chowla
seq=[1]; sums={2}
x=1
while len(seq)<12:
    x+=1
    new = {x+y for y in seq}|{2*x}
    if not (new & sums):
        seq.append(x); sums |= new
print("Mian-Chowla 12:", seq, "span", seq[-1]-seq[0], "ratio vs 11:", (seq[-1]-seq[0])/11)
# --- MH-FatRG numbers
L=256; d0=8; p=8; dh=8; K0=1; N=L*L
print("Cut MH", L*d0*p, "Cut const", (2*L-2)*d0, "phi ratio", sum(2.0**-z for z in range(p+1)), "U ratio", 4*sum(2.0**-z for z in range(p))/2, "dense ratio", 4*p/2)
# --- S5 transposition count expectation
from itertools import permutations
def cycles(perm):
    seen=[False]*5; c=0
    for i in range(5):
        if not seen[i]:
            c+=1; j=i
            while not seen[j]:
                seen[j]=True; j=perm[j]
    return c
ts=[5-cycles(pm) for pm in permutations(range(5))]
mu=np.mean(ts); var=np.var(ts)
print("mean transpositions per random S5 token", mu, "expected for 2048:", 2048*mu, "+/-", math.sqrt(2048*var))
