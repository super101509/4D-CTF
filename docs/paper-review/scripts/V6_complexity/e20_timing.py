import os
import numpy as np, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from e20_chiral_sim import run, s0, sp
# kappa=50 long horizon
fin, fc, _ = run(3, [(0,1),(2,1)], 0, 50.0, T=2000.0)
print("kappa=50 NEG, T=2000: final", np.round(fin,6), " (s+ =", round(sp,6), ")")
# timing: positive instance with long forward chain vs negative instance with t one backward hop away
for kappa in [2.0, 10.0]:
    for L in [4, 8, 16]:
        edges = [(i, i+1) for i in range(L)]
        fin, fc, _ = run(L+1, edges, 0, kappa, T=60.0+10*L)
        print(f"kappa={kappa}: POS forward chain length {L}: target crosses s0 at t={fc[L]:.2f}, final {fin[L]:+.4f}")
    fin, fc, _ = run(3, [(0,1),(2,1)], 0, kappa, T=200.0)
    print(f"kappa={kappa}: NEG (t->a<-s): t crosses s0 at t={fc[2]:.2f}, final {fin[2]:+.4f}")
