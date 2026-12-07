# B10/B11 check 2: take the paper's own discrete link flow (3.12),
#   dU/dt = -eta_U * U * skew(U^T grad_U E),
# with E = Wilson plaquette energy (beta = g^-2 a^-1, H_base = I) + horizontal matter strain
#   (c_lat^2 / 2) * sum w0 ||phi_i - U_ij phi_j||^2, c_lat^2 = c_phys^2 / a^2   (Thm 3.9 scalings),
# on a uniform periodic cubic lattice with U_{x,x+a mu} = exp(a A_mu(x + a mu/2)) for smooth so(3) fields A
# and smooth per-site R^3 fields phi.  Measure the body-frame link velocity Omega = U^T dU/dt (=> dA/dt ~ Omega/a)
# and compare with (i) the correct continuum gradient, (ii) the bracket printed in (3.22), and its a-scaling.
import numpy as np
from scipy.linalg import expm
rng = np.random.default_rng(7)

d = 3
def T(a):
    M = np.zeros((3, 3))
    eps = np.zeros((3, 3, 3))
    eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1
    eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1
    return -eps[a]
Tb = np.array([T(a) for a in range(3)])

# smooth fields as sums of cos(k.x + th) with integer k on [0,2pi)^3
nmodes = 3
def rand_field(ncomp, amp):
    terms = []
    for c in range(ncomp):
        tl = []
        for _ in range(nmodes):
            k = rng.integers(-1, 2, size=3)
            if not k.any():
                k[rng.integers(3)] = 1
            tl.append((amp * rng.normal(), k.astype(float), rng.uniform(0, 2 * np.pi)))
        terms.append(tl)
    return terms
Aterms = [rand_field(3, 0.6) for mu in range(3)]   # A_mu^a
Pterms = rand_field(3, 0.8)                        # phi^b
Pconst = np.array([1.0, -0.5, 0.7])

def evalf(tl, X, der=()):
    # X: (...,3) points; der: tuple of derivative directions
    out = np.zeros(X.shape[:-1])
    for (c, k, th) in tl:
        ph = X @ k + th
        fac = c
        shift = 0.0
        for nu in der:
            fac = fac * k[nu]
            shift += np.pi / 2
        out += fac * np.cos(ph + shift)
    return out

def A_at(mu, X, der=()):
    comps = np.stack([evalf(Aterms[mu][a], X, der) for a in range(3)], -1)
    return np.einsum('...a,abc->...bc', comps, Tb)
def phi_at(X, der=()):
    v = np.stack([evalf(Pterms[b], X, der) for b in range(3)], -1)
    if len(der) == 0:
        v = v + Pconst
    return v

def comm(X, Y):
    return X @ Y - Y @ X

def continuum_terms(X):
    # returns YMdiv[mu] = sum_nu D_nu F_{nu mu}, J[mu] = (D_mu phi) phi^T - phi (D_mu phi)^T at points X
    A = [A_at(m, X) for m in range(3)]
    dA = [[A_at(m, X, (n,)) for n in range(3)] for m in range(3)]          # dA[m][n] = d_n A_m
    ddA = [[[A_at(m, X, (n, r)) for r in range(3)] for n in range(3)] for m in range(3)]  # d_r d_n A_m
    F = [[dA[n][m] - dA[m][n] + comm(A[m], A[n]) for n in range(3)] for m in range(3)]
    # d_r F_{mn} = d_r d_m A_n - d_r d_n A_m + [d_r A_m, A_n] + [A_m, d_r A_n]
    def dF(m, n, r):
        return ddA[n][m][r] - ddA[m][n][r] + comm(dA[m][r], A[n]) + comm(A[m], dA[n][r])
    YM = []
    for mu in range(3):
        s = 0
        for nu in range(3):
            s = s + dF(nu, mu, nu) + comm(A[nu], F[nu][mu])
        YM.append(s)
    ph = phi_at(X)
    J = []
    for mu in range(3):
        Dph = phi_at(X, (mu,)) + np.einsum('...ij,...j->...i', A[mu], ph)
        J.append(np.einsum('...i,...j->...ij', Dph, ph) - np.einsum('...i,...j->...ij', ph, Dph))
    return YM, J

def skew(M):
    return 0.5 * (M - np.swapaxes(M, -1, -2))
def expm_batch(M):
    # Rodrigues for so(3)
    w = np.stack([M[..., 2, 1], M[..., 0, 2], M[..., 1, 0]], -1)
    th = np.linalg.norm(w, axis=-1)[..., None, None]
    I = np.eye(3)
    with np.errstate(invalid='ignore', divide='ignore'):
        s1 = np.where(th > 1e-12, np.sin(th) / th, 1.0)
        s2 = np.where(th > 1e-12, (1 - np.cos(th)) / th**2, 0.5)
    return I + s1 * M + s2 * (M @ M)

def run(N, g=1.3, cphys2=0.9, w0=1.0, check_fd=False):
    a = 2 * np.pi / N
    beta = 1.0 / (g**2 * a)
    clat2 = cphys2 / a**2
    k = clat2 * w0
    idx = np.arange(N) * a
    Xs = np.stack(np.meshgrid(idx, idx, idx, indexing='ij'), -1)     # sites
    U = []
    for mu in range(3):
        e = np.zeros(3); e[mu] = a / 2
        U.append(expm_batch(a * A_at(mu, Xs + e)))                  # U_mu(x) = U_{x,x+a mu}
    phi = phi_at(Xs)
    sh = lambda M, mu, s: np.roll(M, -s, axis=mu)                   # sh(M,mu,+1)(x) = M(x+mu)
    tr = lambda M: np.trace(M, axis1=-2, axis2=-1)
    TT = lambda M: np.swapaxes(M, -1, -2)

    def energy(U, phi):
        E_W = 0.0
        for mu in range(3):
            for nu in range(mu + 1, 3):
                P = U[mu] @ sh(U[nu], mu, 1) @ TT(sh(U[mu], nu, 1)) @ TT(U[nu])
                E_W += beta * np.sum(3 - tr(P))
        E_m = 0.0
        for mu in range(3):
            r = phi - np.einsum('...ij,...j->...i', U[mu], sh(phi, mu, 1))
            E_m += 0.5 * k * np.sum(r**2)
        return E_W, E_m

    # analytic body-frame Riemannian gradients Omega_g = skew(U^T grad_U E)
    OmW, OmM = [], []
    for mu in range(3):
        Sig = 0
        for nu in range(3):
            if nu == mu:
                continue
            S1 = sh(U[nu], mu, 1) @ TT(sh(U[mu], nu, 1)) @ TT(U[nu])                       # forward staple
            S2 = TT(sh(sh(U[nu], mu, 1), nu, -1)) @ TT(sh(U[mu], nu, -1)) @ sh(U[nu], nu, -1)  # backward staple
            Sig = Sig + S1 + S2
        gradE = -beta * TT(Sig)                       # Euclidean gradient of beta*sum(d - tr(U Sig))
        OmW.append(skew(TT(U[mu]) @ gradE))
        gradM = -k * np.einsum('...i,...j->...ij', phi - np.einsum('...ij,...j->...i', U[mu], sh(phi, mu, 1)), sh(phi, mu, 1))
        OmM.append(skew(TT(U[mu]) @ gradM))

    if check_fd:
        # finite-difference check of the analytic gradients on a few random links
        for trial in range(4):
            mu = rng.integers(3); site = tuple(rng.integers(N, size=3))
            Xd = rng.normal(size=3); Xm = np.einsum('a,abc->bc', Xd, Tb)
            h = 1e-6
            def Etot(t):
                Uc = [u.copy() for u in U]
                Uc[mu][site] = Uc[mu][site] @ expm(t * Xm)
                ew, em = energy(Uc, phi)
                return ew, em
            (wp, mp), (wm, mm) = Etot(h), Etot(-h)
            fdW, fdM = (wp - wm) / (2 * h), (mp - mm) / (2 * h)
            anW = np.sum(OmW[mu][site] * Xm); anM = np.sum(OmM[mu][site] * Xm)
            print(f'   FD check link mu={mu} site={site}: Wilson FD {fdW:+.8e} analytic {anW:+.8e} | matter FD {fdM:+.8e} analytic {anM:+.8e}')

    # continuum predictions at link midpoints
    resW, resM, nW, nM, cosW_paper, cosM_paper = [], [], [], [], [], []
    num = {'W': 0, 'M': 0, 'Wp': 0, 'Mp': 0}
    for mu in range(3):
        e = np.zeros(3); e[mu] = a / 2
        YM, J = continuum_terms(Xs + e)
        predW = -a**2 / g**2 * YM[mu]                 # a^2 * (exact L2 gradient of (1/4g^2) int |F|^2)
        predM = cphys2 * w0 / (2 * a) * J[mu]         # a^2 * (exact L2 gradient of (c^2 w0/(2 a^3)) int |D phi|^2)
        resW.append(np.linalg.norm(OmW[mu] - predW) / np.linalg.norm(predW))
        resM.append(np.linalg.norm(OmM[mu] - predM) / np.linalg.norm(predM))
        nW.append(np.linalg.norm(OmW[mu]) / np.sqrt(N**3)); nM.append(np.linalg.norm(OmM[mu]) / np.sqrt(N**3))
        # implied dA/dt from (3.12) with eta_U = 1: Adot = -Omega_g / a
        AdotW = -OmW[mu] / a; AdotM = -OmM[mu] / a
        paperW = -(1 / g**2) * YM[mu]                                  # -eta_U * g^-2 sum D_nu F_{nu mu}
        paperM = -cphys2 * w0 * (-J[mu])                               # -eta_U * c^2 w0 (phi Dphi^T - Dphi phi^T) = +c^2 w0 J
        num['W'] += np.sum(AdotW * paperW); num['Wp'] += np.sqrt(np.sum(AdotW**2) * np.sum(paperW**2))
        num['M'] += np.sum(AdotM * paperM); num['Mp'] += np.sqrt(np.sum(AdotM**2) * np.sum(paperM**2))
    return a, np.mean(resW), np.mean(resM), np.mean(nW), np.mean(nM), num['W'] / num['Wp'], num['M'] / num['Mp'], energy(U, phi)

print('Thm 3.9 scalings: beta = g^-2 a^-1, c_lat^2 = c_phys^2/a^2, per-site phi = O(1)')
run(6, check_fd=True)
rows = []
for N in [8, 16, 32, 64]:
    a, rW, rM, nW, nM, cW, cM, (EW, EM) = run(N)
    rows.append((a, nW, nM))
    print(f'N={N:3d} a={a:.4f} | rel.err Omega_W vs -a^2 g^-2 sum D_nu F_numu: {rW:.2e} | rel.err Omega_M vs (c^2w0/2a)J: {rM:.2e} '
          f'| rms|Omega_W|={nW:.3e} rms|Omega_M|={nM:.3e} ratio W/M={nW/nM:.3e} | cos(Adot_W, paper YM term)={cW:+.6f} cos(Adot_M, paper matter term)={cM:+.6f} | E_W={EW:.4f} E_M={EM:.2f}')
rows = np.array(rows)
pW = np.polyfit(np.log(rows[:, 0]), np.log(rows[:, 1]), 1)[0]
pM = np.polyfit(np.log(rows[:, 0]), np.log(rows[:, 2]), 1)[0]
print(f'fitted scaling exponents: |Omega_Wilson| ~ a^{pW:.3f}, |Omega_matter| ~ a^{pM:.3f}, ratio ~ a^{pW-pM:.3f}')
