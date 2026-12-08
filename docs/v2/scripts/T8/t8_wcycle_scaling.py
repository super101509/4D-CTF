"""Chapter 8, Sections 8.3/8.4: W-cycle of the ideal 2-slot hierarchy on uniform pi-flux, as a function of L and of the
correlation length xi = delta^{-1/2}: fixed delta = 0.01 (xi = 10, v1.1 Table 4), delta = 1e-4 (xi = 100, v2.0),
and critical scaling delta = 1/L^2 (xi = L). Two coarse smoothers: 'plain' (Richardson 0.14 on every level) and
'scaled' (omega_z = 0.14*lambda_max(A_0)/lambda_max(A_z)). Also prints work per cycle (flops / fine matvec).
Run: OMP_NUM_THREADS=1 python3 -I t8_wcycle_scaling.py
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.dont_write_bytecode = True  # write nothing next to the scripts or into cwd
import numpy as np
from t8_common import rho_TG_formula
from t8_mg import Hierarchy

OMEGA = 0.14
args = sys.argv[1:]
series = [a for a in args if not a.isdigit()] or ['crit', 'xi100', 'fixed']
Ls = [int(a) for a in args if a.isdigit()] or [8, 16, 32, 64, 128, 256]
ALL = {'fixed': ("delta=0.01 (xi=10)", lambda L: 0.01), 'xi100': ("delta=1e-4 (xi=100)", lambda L: 1e-4),
       'crit': ("delta=1/L^2 (xi=L)", lambda L: 1.0 / L ** 2)}
print("columns: rho_TG (exact, Thm 8.5) | rho_W plain | rho_W scaled | kappa_cyc(scaled) | work/cycle in fine matvecs (scalar impl.)")
for key in series:
    label, dfun = ALL[key]
    print(f"\n--- {label} ---")
    for L in Ls:
        d = dfun(L)
        t0 = time.time()
        rb = (1 - OMEGA * d) ** 4
        rtg, _ = rho_TG_formula(L, d)
        Hp = Hierarchy(L, d, smoother='plain')
        rp = Hp.rho_W()
        Hs = Hierarchy(L, d, smoother='scaled')
        rs = Hs.rho_W()
        fine_mv = 2 * Hs.A[0].nnz
        wc = Hs.work_per_cycle() / fine_mv
        print(f" L={L:4d} lev={Hs.nlev} delta={d:.2e}: rho_TG={rtg:.4f} | rho_W plain={rp:.4f} | rho_W scaled={rs:.4f} "
              f"| kappa_cyc={np.log(rs)/np.log(rb):9.1f}x | W={wc:5.2f} fine matvecs/cycle | omega_z={np.round(Hs.omega,3).tolist()} ({time.time()-t0:.1f}s)",
              flush=True)
