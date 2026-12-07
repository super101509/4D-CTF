"""Assemble quadratic form of E_s^par + E_RG^perp on an MH-FatRG pyramid (Theorem 3.7 / Prop 3.8)."""
import numpy as np, math, scipy.sparse as sp, scipy.sparse.linalg as spla
from scipy.stats import special_ortho_group
rng = np.random.default_rng(4)

def assemble(X0, Y0, K0=1, dh=2, c2=1.0, wpar0=1.0, wperp0=1.0, tau0=1.0, randomU=False):
    L = max(X0, Y0); Z = math.ceil(math.log2(L)) + 1
    Xz = [math.ceil(X0/2**z) for z in range(Z)]; Yz = [math.ceil(Y0/2**z) for z in range(Z)]
    Kz = [K0 * 2**z for z in range(Z)]; Dz = [k*dh for k in Kz]
    off = {}; n = 0
    for z in range(Z):
        for x in range(Xz[z]):
            for y in range(Yz[z]):
                off[(x, y, z)] = n; n += Dz[z]
    rows, cols, vals = [], [], []
    mass = np.zeros(n)
    def addblock(i0, j0, B):
        B = sp.coo_matrix(B); rows.extend(B.row + i0); cols.extend(B.col + j0); vals.extend(B.data)
    def randblock(D):
        if not randomU: return np.eye(D)
        M = np.zeros((D, D))
        for k in range(D // dh): M[k*dh:(k+1)*dh, k*dh:(k+1)*dh] = special_ortho_group.rvs(dh, random_state=rng)
        return M
    def add_edge_term(i0, Di, j0, Dj, A, Bm, coef):
        # coef * ||A x_i - Bm x_j||^2 -> quadratic form 2*coef*[A^T A, -A^T B; -B^T A, B^T B] (Hessian)
        addblock(i0, i0, 2*coef*A.T@A); addblock(j0, j0, 2*coef*Bm.T@Bm)
        addblock(i0, j0, -2*coef*A.T@Bm); addblock(j0, i0, -2*coef*Bm.T@A)
    nhoriz = 0; nvert_params = 0; nhoriz_params = 0
    for z in range(Z):
        wpar = 4**z * wpar0; D = Dz[z]
        for x in range(Xz[z]):
            for y in range(Yz[z]):
                mass[off[(x,y,z)]:off[(x,y,z)]+D] = 4**z * tau0**2
                for (xx, yy) in [(x+1, y), (x, y+1)]:
                    if xx < Xz[z] and yy < Yz[z]:
                        add_edge_term(off[(x,y,z)], D, off[(xx,yy,z)], D, np.eye(D), randblock(D), c2/2*wpar)
                        nhoriz += 1; nhoriz_params += Kz[z]*dh*dh
    eps = {(0,0): 1, (1,0): -1, (0,1): -1, (1,1): 1}
    for z in range(Z-1):
        wperp = 4**z * wperp0; Dc = Dz[z]
        for X in range(Xz[z+1]):
            for Y in range(Yz[z+1]):
                P = off[(X, Y, z+1)]
                chs = [((2*X+a, 2*Y+b, z), eps[(a, b)]) for a in (0,1) for b in (0,1) if (2*X+a, 2*Y+b, z) in off]
                # scaling slot: c2/2 * wperp/4 * sum ||phiP0 - U0 phic||^2
                for (c, e) in chs:
                    add_edge_term(P, Dc, off[c], Dc, np.eye(Dc), randblock(Dc), c2/2*wperp/4)
                    nvert_params += 2*Kz[z]*dh*dh
                # wavelet slot: c2/2 * wperp * ||phiP1 - 1/4 sum eps U1 phic||^2  (collective 5-node term)
                # build linear map R: r = S1 xP - 1/4 sum eps U1 x_c
                idx = [P + Dc] + [off[c] for (c, e) in chs]
                mats = [np.eye(Dc)] + [-0.25*e*randblock(Dc) for (c, e) in chs]
                for a_i, A in zip(idx, mats):
                    for b_i, B in zip(idx, mats):
                        addblock(a_i, b_i, c2*wperp*A.T@B)
    Kmat = sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
    return Kmat, mass, dict(Z=Z, n=n, nhoriz_params=nhoriz_params, nvert_params=nvert_params, N=X0*Y0, Kz=Kz)

# (1) zero mode on 4x4 -> 2x2 -> 1x1 volume-matched pyramid
Kmat, mass, info = assemble(4, 4, K0=1, dh=2)
A = np.diag(mass**-0.5) @ Kmat.toarray() @ np.diag(mass**-0.5)
ev = np.linalg.eigvalsh(A)
print('4x4->2x2->1x1 (U=I): lowest eigenvalues of M^-1/2 K M^-1/2:', np.round(ev[:4], 17), ' #zero modes:', int(np.sum(np.abs(ev) < 1e-12)), ' lambda_max:', ev[-1])
# (2) lambda_max(M^-1 K) vs L under volume-matched scaling
for L in [4, 8, 16, 32, 64]:
    Kmat, mass, info = assemble(L, L, K0=1, dh=2, randomU=(L <= 32))
    Dm = sp.diags(mass**-0.5); A = Dm @ Kmat @ Dm
    lmax = spla.eigsh(A, k=1, which='LA', return_eigenvectors=False)[0]
    print(f'L={L}: lambda_max(M^-1 K) = {lmax:.4f}')
# (3) link storage (vertical) vs paper's bound 4 N K0 dh^2 ; horizontal vs 4 N K0 dh^2
for (X0, Y0) in [(64, 64), (256, 256), (257, 257), (1024, 1), (4096, 1), (4096, 2)]:
    L = max(X0, Y0); Z = math.ceil(math.log2(L)) + 1; K0, dh = 1, 8
    Xz = [math.ceil(X0/2**z) for z in range(Z)]; Yz = [math.ceil(Y0/2**z) for z in range(Z)]
    vert = sum(Xz[z]*Yz[z] * 2*K0*2**z*dh*dh for z in range(Z-1))       # each child vertex: 2 slots x K_z heads x dh^2
    horiz = sum(((Xz[z]-1)*Yz[z] + Xz[z]*(Yz[z]-1)) * K0*2**z*dh*dh for z in range(Z))
    N = X0*Y0
    print(f'{X0}x{Y0}: vertical/(4 N K0 dh^2) = {vert/(4*N*K0*dh*dh):.3f}, horizontal/(4 N K0 dh^2) = {horiz/(4*N*K0*dh*dh):.3f}, total/(N K0 dh^2) = {(vert+horiz)/(N*K0*dh*dh):.2f} (paper: < 8)')

print('--- saturation check of lambda_max(M^-1 K) (Gershgorin bound on M^-1/2 K M^-1/2 in brackets) ---')
for randomU in (False, True):
    for L in [4, 8, 16, 32, 64, 128]:
        if randomU and L > 64: continue
        Kmat, mass, info = assemble(L, L, K0=1, dh=2, randomU=randomU)
        Dm = sp.diags(mass**-0.5); A = (Dm @ Kmat @ Dm).tocsr()
        lmax = spla.eigsh(A, k=1, which='LA', return_eigenvectors=False)[0]
        gersh = np.abs(A).sum(axis=1).max()
        print(f'randomU={randomU} L={L}: lambda_max={lmax:.4f}  [Gershgorin {gersh:.3f}]')
