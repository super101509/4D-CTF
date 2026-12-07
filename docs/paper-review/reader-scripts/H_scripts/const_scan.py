import os
import numpy as np, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vm_pyramid import build, eigs
for L in [32,64,128,256,512,1024]:
    K,m,_ = build(1,L,mode="const",vert_conv="child")
    ev = eigs(K,m); Z=int(np.log2(L))+1
    print(f"1D const L={L}: lam2={ev[1]:.5f} lam2*L/log2L={ev[1]*L/np.log2(L):.3f} lam2*L={ev[1]*L:.3f}")
for L in [8,16,32,64]:
    K,m,_ = build(2,L,mode="const",vert_conv="child")
    ev = eigs(K,m)
    print(f"2D const L={L}: lam2={ev[1]:.5f} lam2*L={ev[1]*L:.3f}")
