import os
import numpy as np, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vm_pyramid import build, eigs
for eta in [0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 4.0]:
    K,m,_ = build(2,32,eta=eta,vert_conv="quarter")
    ev = eigs(K,m)
    print(f"2D L=32 quarter eta={eta}: lam2={ev[1]:.5f} lammax={ev[-1]:.4f}")
