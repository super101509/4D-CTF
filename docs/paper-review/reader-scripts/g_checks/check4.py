import numpy as np
# two-scale stratified model: M=I, Gamma=diag(g0,g1), H=w^2 I, G=[[0,-k],[k,0]]
def slow_rate(g0,g1,w,k):
    Gm=np.array([[0,-k],[k,0.]]); Gam=np.diag([g0,g1]); H=w**2*np.eye(2)
    A=np.block([[np.zeros((2,2)),np.eye(2)],[-H,-(Gam-Gm)]])
    return -np.max(np.linalg.eigvals(A).real)
for (g0,g1,w) in [(2.0,0.2,1.0),(2.0,0.2,3.0),(2.0,0.0125,1.0)]:
    base=slow_rate(g0,g1,w,0)
    ks=np.linspace(0,10,2001); rates=[slow_rate(g0,g1,w,k) for k in ks]
    j=int(np.argmax(rates))
    paper=lambda k: g1/2 + k**2*g0/(2*(g0**2+k**2))
    print(f"g0={g0},g1={g1},w={w}: base={base:.4f}, best={rates[j]:.4f} at kappa={ks[j]:.3f}, accel={rates[j]/base:.2f}x;"
          f" paper-formula at kappa=sqrt(g0g1)={paper(np.sqrt(g0*g1)):.4f} vs exact {slow_rate(g0,g1,w,np.sqrt(g0*g1)):.4f};"
          f" trace cap (g0+g1)/4={(g0+g1)/4:.4f}; paper formula large-kappa limit={(g0+g1)/2:.4f}")
