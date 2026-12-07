"""D18: operation count (multiply-adds over nonzeros) of the Table-4 AG-MG W-cycle vs the 4-sweep bare baseline.
Fine: 4L^2 dofs; nnz/row = 5 (uniform Landau gauge, links = +-I) or 17 (scrambled: diag self block + 4 dense 4x4 links).
Coarse (z>=1): 8 dofs per coarse site (n_c = 2 d_h), 5-point Galerkin stencil of dense 8x8 blocks -> 40 nnz/row.
P_0: 16x8 dense per 2x2 block -> 8 nnz per fine row; P_z (z>=1): 32x8 per block -> 8 nnz per row of level z.
Per visit of a non-coarsest level: 4 smoothing matvecs + 1 residual matvec + restriction + prolongation.
W-cycle (gamma=2): level z visited 2^z times; coarsest (2x2 sites, 32 dofs) solved directly (dense LU solve ~ 32^2)."""
import numpy as np
rho_bare = (1-0.14*0.01)**4
table = {  # (regime, L): (levels, rho_W, quoted speedup)
 ('uniform',8):(3,0.447,143.6), ('uniform',16):(4,0.540,109.9), ('uniform',32):(5,0.625,84.0), ('uniform',64):(6,0.564,102.3),
 ('scrambled',8):(3,0.447,143.5), ('scrambled',16):(4,0.541,109.7), ('scrambled',32):(5,0.570,100.2), ('scrambled',64):(6,0.565,101.8)}
print("check paper speedup formula ln(rho_W)/ln(rho_bare):")
for k,(Z,rw,s) in table.items():
    print(f"  {k}: {np.log(rw)/np.log(rho_bare):.1f} (paper {s})")
print()
for regime, nnz_fine in [('uniform',5), ('scrambled',17)]:
    for L in [8,16,32,64]:
        Z, rw, s = table[(regime,L)]
        n = [4*L*L] + [8*(L//2**z)**2 for z in range(1,Z)]
        nnzA = [n[0]*nnz_fine] + [40*n[z] for z in range(1,Z)]
        nnzP = [8*n[z] for z in range(Z-1)]
        visit = [5*nnzA[z] + 2*nnzP[z] for z in range(Z-1)]
        coarse_solve = n[Z-1]**2
        W = sum(2**z*visit[z] for z in range(Z-1)) + 2**(Z-1)*coarse_solve
        # paper-style accounting: only smoothing+residual matvecs, ignoring P
        Wm = sum(2**z*5*nnzA[z] for z in range(Z-1))
        bare4 = 4*nnzA[0]
        paper_claim = sum((2/4)**z for z in range(Z))
        print(f"{regime:9s} L={L:2d} Z={Z}: dofs={n}  W/W0(fine visit)={W/visit[0]:5.2f} [matvec-only {Wm/(5*nnzA[0]):5.2f}]"
              f"  paper sum={paper_claim:.3f}  W/(4 bare sweeps)={W/bare4:5.2f}  work-normalized speedup={s*bare4/W:5.1f}x")
