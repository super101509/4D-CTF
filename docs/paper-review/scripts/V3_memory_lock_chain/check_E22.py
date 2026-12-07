"""E22: algebra of the B.1 Part (c) contraction recursion and the exact tan-law map."""
import numpy as np

tb = np.pi/4
rho, delta, Ceps = 0.9, 0.5, 0.01
cond_paper = Ceps < (1-rho)*(tb-delta)
fp = (rho*delta + Ceps)/(1-rho)
print(f"paper condition C*eps < (1-rho)(theta_basin-delta): {Ceps} < {(1-rho)*(tb-delta):.5f} -> {cond_paper}")
print(f"claimed bound sup theta_n <= (rho*delta+C eps)/(1-rho) = {fp:.4f} rad  vs theta_basin = {tb:.4f}")
# iterate the recursion as equality from theta_0 = 0 and watch the post-write angle
th = 0.0
for n in range(1, 6):
    post = th + delta
    th = rho*post + Ceps
    print(f"  n={n}: post-write angle theta_(n-1)+delta = {post:.4f} ({'inside' if post < tb else 'OUTSIDE'} basin); residual -> {th:.4f}")
# correct closing condition: sup theta_n + delta < theta_basin  <=>  delta + C eps < (1-rho) theta_basin
print(f"correct condition delta + C eps < (1-rho) theta_basin: {delta+Ceps} < {(1-rho)*tb:.4f} -> {delta+Ceps < (1-rho)*tb}")
# symbolic check of the equivalence
import sympy as sp
r, dl, c, T = sp.symbols('rho delta c T', positive=True)
lhs = sp.simplify((r*dl + c)/(1-r) + dl - T)
print("(rho d + c)/(1-rho) + d - T  =", sp.simplify(sp.together(lhs)), " -> <0 iff d + c < (1-rho) T")
# with the paper's condition, the paper's own claimed inequality (rho d + c)/(1-rho) < T needs rho<1/2:
# substitute c = (1-rho)(T-d) (boundary of paper's condition)
expr = sp.simplify(((r*dl + (1-r)*(T-dl))/(1-r)) - T)
print("at boundary of paper's condition: (rho d + c)/(1-rho) - T =", sp.factor(expr))

# exact coordinate-plane tan law map f(theta) = 0.5*arctan(g*tan(2 theta)), g = exp(-eta mu dt)
for g in [0.5, 0.1, 0.01]:
    th = np.linspace(1e-6, tb-1e-9, 200001)
    f = 0.5*np.arctan(g*np.tan(2*th))
    ratio = f/th
    slope = g/(np.cos(2*th)**2 + g**2*np.sin(2*th)**2)
    print(f"gamma={g}: ratio f/theta at 0 -> {ratio[0]:.4f}, at pi/4^- -> {ratio[-1]:.6f}; "
          f"monotone ratio? {np.all(np.diff(ratio) >= -1e-12)}; slope near pi/4 = {slope[-1]:.3f} (1/gamma={1/g:.1f})")
