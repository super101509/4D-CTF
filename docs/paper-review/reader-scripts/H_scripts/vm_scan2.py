import os
import numpy as np, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vm_pyramid import build, eigs
for D in [1,2]:
    for L in [8,16,32,64,128,256,512] if D==1 else [8,16,32,64]:
        eta = 1.0 if D==1 else 2.0   # gives vertical per-edge weight V_z/2
        K,m,_ = build(D,L,eta=eta,vert_conv="quarter")
        ev = eigs(K,m)
        Z = int(np.log2(L))+1
        print(f"D={D} L={L} Z={Z}: lam2={ev[1]:.5f}  1-cos(pi/Z)={1-np.cos(np.pi/Z):.5f}  lam2*Z^2={ev[1]*Z*Z:.3f} lammax={ev[-1]:.4f}")
