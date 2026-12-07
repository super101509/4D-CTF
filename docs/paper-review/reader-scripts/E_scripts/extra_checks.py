import numpy as np, math
# B.1 recursion: paper's condition vs correct condition
rho, theta_b, delta, Ceps = 0.9, math.pi/4, 0.5, 0.01
print("paper cond C eps < (1-rho)(theta_b-delta):", Ceps < (1-rho)*(theta_b-delta))
fp = (rho*delta+Ceps)/(1-rho)
print("fixed point sup theta =", fp, " < theta_b?", fp < theta_b, " fp+delta<theta_b?", fp+delta<theta_b)
print("correct cond delta + C eps < (1-rho) theta_b:", delta+Ceps < (1-rho)*theta_b)
# non-uniform contraction of tan(2 theta) law: map x->0.5*arctan(r*tan(2x))
r = math.exp(-1.0)
for x in [0.05, 0.3, 0.6, 0.75, 0.78]:
    g = 0.5*math.atan(r*math.tan(2*x)); 
    slope = r/(math.cos(2*x)**2 + r*r*math.sin(2*x)**2)
    print(f"theta={x:.2f}: mapped={g:.4f} ratio={g/x:.3f} local slope={slope:.3f}")
# E_cell soft-Higgs negativity
lam, kappa = 4.0, 1.0
eps = np.linspace(0,0.2,20001)
E = kappa/8*(1-(1+eps))*2*2 + lam/4*((1+eps)**2-1)**2
print("min clause+Higgs energy along radial stretch:", E.min(), "at eps", eps[E.argmin()], " prediction -k^2/(16 lam)=", -kappa**2/(16*lam))
# Schmitt re-arm inequality check: eta < th_lo/th_hi with a_peak > th_hi
th_lo, th_hi, a_peak = 0.2, 0.5, 1.0
eta = 0.99*th_lo/th_hi
print("eta*a_peak =", eta*a_peak, " vs th_lo =", th_lo, " re-armed?", eta*a_peak < th_lo)
