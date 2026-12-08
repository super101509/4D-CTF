"""Chapter 8, Section 8.8 (reviews B10, B11): the v1.1 lattice link flow (3.12) on a uniform periodic D-dimensional
lattice (D = 2: one horizontal layer of the v2.0 complex; D = 3: the cubic grid of v1.1 Thm 3.9), SO(3) colour.

Lattice energy (per-site matter field phi, midpoint links U_mu(x) = exp(a A_mu(x + a e_mu / 2))):
   E = beta * sum_{x, mu<nu} (3 - tr P_munu(x))                                  (Wilson, H_base = I)
     + (k/2) * sum_{x, mu} ||phi(x) - U_mu(x) phi(x + a e_mu)||^2                  (k = c_lat^2 w0)
     - (mu_U/2) * sum_{x, mu} ln det(c_U I + sym(U_mu(x)))                         (log-det anchor, U_base = I)
Flow (3.12): dU/dt = -eta_U U skew(U^T grad_U E), so a dA/dt = -eta_U Omega_grad (Omega_grad = body-frame gradient).

Scalings compared:
  'v1.1'      : beta = g^-2 a^-1, k = c^2 w0 / a^2, mu_U = 0, eta_U = 1            (v1.1 Thm 3.9, D = 3)
  'corrected' : beta = g^-2 a^-4, k = c^2 w0 / a^2, mu_U = 2 (c_U+1) m_U^2 a^-2, eta_U = eta_A a^2   (Theorem 8.21, Proposition 8.22)
For each N we print the relative L2 error of the lattice dA/dt against the corrected continuum equation (3.22')
   dA_mu/dt = eta_A [ g^-2 sum_nu D_nu F_numu + (c^2 w0 / 2)(phi (D_mu phi)^T - (D_mu phi) phi^T) - m_U^2 A_mu ],
the cosine with the printed (3.22), and the sizes of the Yang-Mills and current parts (their ratio must stay O(1)).
Analytic gradients are checked against central finite differences.
Run: OMP_NUM_THREADS=1 python3 -I t8_continuum_lattice.py
"""
import numpy as np
from scipy.linalg import expm

rng = np.random.default_rng(11)
EPS3 = np.zeros((3, 3, 3))
EPS3[0, 1, 2] = EPS3[1, 2, 0] = EPS3[2, 0, 1] = 1
EPS3[0, 2, 1] = EPS3[2, 1, 0] = EPS3[1, 0, 2] = -1
Tb = np.array([-EPS3[a] for a in range(3)])          # so(3) basis, (T_a)_{bc} = -eps_{abc}
G_YM, C2W0, M_U, C_U, ETA_A = 1.3, 0.9, 0.7, 1.5, 1.0


def make_fields(D, nmodes=3):
    def rand_field(ncomp, amp):
        out = []
        for _ in range(ncomp):
            tl = []
            for _ in range(nmodes):
                k = rng.integers(-1, 2, size=D)
                if not k.any():
                    k[rng.integers(D)] = 1
                tl.append((amp * rng.normal(), k.astype(float), rng.uniform(0, 2 * np.pi)))
            out.append(tl)
        return out
    return [rand_field(3, 0.6) for _ in range(D)], rand_field(3, 0.8), np.array([1.0, -0.5, 0.7])


def evalf(tl, X, der=()):
    out = np.zeros(X.shape[:-1])
    for (c, k, th) in tl:
        fac = c
        for nu in der:
            fac = fac * k[nu]
        out += fac * np.cos(X @ k + th + 0.5 * np.pi * len(der))
    return out


def comm(X, Y):
    return X @ Y - Y @ X


def skew(M):
    return 0.5 * (M - np.swapaxes(M, -1, -2))


def TT(M):
    return np.swapaxes(M, -1, -2)


def expm_so3(M):
    w = np.stack([M[..., 2, 1], M[..., 0, 2], M[..., 1, 0]], -1)
    th = np.linalg.norm(w, axis=-1)[..., None, None]
    with np.errstate(invalid='ignore', divide='ignore'):
        s1 = np.where(th > 1e-12, np.sin(th) / th, 1.0)
        s2 = np.where(th > 1e-12, (1 - np.cos(th)) / th ** 2, 0.5)
    return np.eye(3) + s1 * M + s2 * (M @ M)


class Model:
    def __init__(self, D):
        self.D = D
        self.Aterms, self.Pterms, self.Pconst = make_fields(D)

    def A_at(self, mu, X, der=()):
        comps = np.stack([evalf(self.Aterms[mu][a], X, der) for a in range(3)], -1)
        return np.einsum('...a,abc->...bc', comps, Tb)

    def phi_at(self, X, der=()):
        v = np.stack([evalf(self.Pterms[b], X, der) for b in range(3)], -1)
        return v + self.Pconst if len(der) == 0 else v

    def continuum(self, X, mu):
        """sum_nu D_nu F_numu, J_mu = (D_mu phi) phi^T - phi (D_mu phi)^T and A_mu at the points X."""
        D = self.D
        A = [self.A_at(m, X) for m in range(D)]
        dA = [[self.A_at(m, X, (n,)) for n in range(D)] for m in range(D)]          # dA[m][n] = d_n A_m

        def dF(m, n, r):     # d_r F_mn,  F_mn = d_m A_n - d_n A_m + [A_m, A_n]
            return (self.A_at(n, X, (m, r)) - self.A_at(m, X, (n, r)) + comm(dA[m][r], A[n]) + comm(A[m], dA[n][r]))
        YM = 0
        for nu in range(D):
            if nu == mu:
                continue
            F_numu = dA[mu][nu] - dA[nu][mu] + comm(A[nu], A[mu])
            YM = YM + dF(nu, mu, nu) + comm(A[nu], F_numu)
        ph = self.phi_at(X)
        Dph = self.phi_at(X, (mu,)) + np.einsum('...ij,...j->...i', A[mu], ph)
        J = np.einsum('...i,...j->...ij', Dph, ph) - np.einsum('...i,...j->...ij', ph, Dph)
        return YM, J, A[mu]


def lattice(model, N, beta, k, muU):
    D = model.D
    a = 2 * np.pi / N
    grid = np.meshgrid(*([np.arange(N) * a] * D), indexing='ij')
    Xs = np.stack(grid, -1)
    U = []
    for mu in range(D):
        e = np.zeros(D); e[mu] = a / 2
        U.append(expm_so3(a * model.A_at(mu, Xs + e)))
    phi = model.phi_at(Xs)
    sh = lambda M, mu, s: np.roll(M, -s, axis=mu)
    return a, Xs, U, phi, sh


def energy(U, phi, sh, D, beta, k, muU):
    EW = 0.0
    for mu in range(D):
        for nu in range(mu + 1, D):
            P = U[mu] @ sh(U[nu], mu, 1) @ TT(sh(U[mu], nu, 1)) @ TT(U[nu])
            EW += beta * np.sum(3 - np.trace(P, axis1=-2, axis2=-1))
    EM = 0.0
    EA = 0.0
    for mu in range(D):
        r = phi - np.einsum('...ij,...j->...i', U[mu], sh(phi, mu, 1))
        EM += 0.5 * k * np.sum(r ** 2)
        if muU:
            EA += -0.5 * muU * np.sum(np.linalg.slogdet(C_U * np.eye(3) + 0.5 * (U[mu] + TT(U[mu])))[1])
    return EW, EM, EA


def body_gradients(U, phi, sh, D, beta, k, muU):
    OmW, OmM, OmA = [], [], []
    for mu in range(D):
        Sig = 0
        for nu in range(D):
            if nu == mu:
                continue
            S1 = sh(U[nu], mu, 1) @ TT(sh(U[mu], nu, 1)) @ TT(U[nu])
            S2 = TT(sh(sh(U[nu], mu, 1), nu, -1)) @ TT(sh(U[mu], nu, -1)) @ sh(U[nu], nu, -1)
            Sig = Sig + S1 + S2
        OmW.append(skew(TT(U[mu]) @ (-beta * TT(Sig))))
        res = phi - np.einsum('...ij,...j->...i', U[mu], sh(phi, mu, 1))
        gradM = -k * np.einsum('...i,...j->...ij', res, sh(phi, mu, 1))
        OmM.append(skew(TT(U[mu]) @ gradM))
        if muU:
            Mm = C_U * np.eye(3) + 0.5 * (U[mu] + TT(U[mu]))
            OmA.append(skew(TT(U[mu]) @ (-0.5 * muU * np.linalg.inv(Mm))))
        else:
            OmA.append(np.zeros_like(OmM[-1]))
    return OmW, OmM, OmA


def scalings(name, a):
    if name == 'v1.1':
        return dict(beta=1 / (G_YM ** 2 * a), k=C2W0 / a ** 2, muU=0.0, etaU=1.0)
    return dict(beta=1 / (G_YM ** 2 * a ** 4), k=C2W0 / a ** 2, muU=2 * (C_U + 1) * M_U ** 2 / a ** 2, etaU=ETA_A * a ** 2)


def fd_check(model, N, name):
    a = 2 * np.pi / N
    s = scalings(name, a)
    a, Xs, U, phi, sh = lattice(model, N, s['beta'], s['k'], s['muU'])
    D = model.D
    OmW, OmM, OmA = body_gradients(U, phi, sh, D, s['beta'], s['k'], s['muU'])
    worst = 0.0
    for _ in range(4):
        mu = int(rng.integers(D)); site = tuple(rng.integers(N, size=D))
        Xm = np.einsum('a,abc->bc', rng.normal(size=3), Tb)
        h = 1e-6
        vals = []
        for t in (h, -h):
            Uc = [u.copy() for u in U]
            Uc[mu][site] = Uc[mu][site] @ expm(t * Xm)
            vals.append(np.array(energy(Uc, phi, sh, D, s['beta'], s['k'], s['muU'])))
        fd = (vals[0] - vals[1]) / (2 * h)
        an = np.array([np.sum(O[mu][site] * Xm) for O in (OmW, OmM, OmA)])
        scale = np.abs(an).max() + 1e-300
        worst = max(worst, np.abs(fd - an).max() / scale)
    return worst


def run(model, N, name):
    D = model.D
    a = 2 * np.pi / N
    s = scalings(name, a)
    a, Xs, U, phi, sh = lattice(model, N, s['beta'], s['k'], s['muU'])
    OmW, OmM, OmA = body_gradients(U, phi, sh, D, s['beta'], s['k'], s['muU'])
    num = dict(err=0.0, ref=0.0, dotp=0.0, nl=0.0, np_=0.0, YM=0.0, CUR=0.0)
    for mu in range(D):
        e = np.zeros(D); e[mu] = a / 2
        YM, J, Amu = model.continuum(Xs + e, mu)
        AdotW = -s['etaU'] * OmW[mu] / a
        AdotM = -s['etaU'] * OmM[mu] / a
        AdotA = -s['etaU'] * OmA[mu] / a
        Adot = AdotW + AdotM + AdotA
        corr = ETA_A * (YM / G_YM ** 2 - 0.5 * C2W0 * J - (M_U ** 2 * Amu if s['muU'] else 0.0))
        printed = -ETA_A * (YM / G_YM ** 2 - C2W0 * J + (M_U ** 2 * Amu if s['muU'] else 0.0))
        num['err'] += np.sum((Adot - corr) ** 2); num['ref'] += np.sum(corr ** 2)
        num['dotp'] += np.sum(Adot * printed); num['nl'] += np.sum(Adot ** 2); num['np_'] += np.sum(printed ** 2)
        num['YM'] += np.sum(AdotW ** 2); num['CUR'] += np.sum(AdotM ** 2)
    nsite = N ** D
    return (a, np.sqrt(num['err'] / num['ref']), num['dotp'] / np.sqrt(num['nl'] * num['np_']),
            np.sqrt(num['YM'] / (D * nsite)), np.sqrt(num['CUR'] / (D * nsite)))


for D, Ns in [(2, [16, 32, 64, 128, 256]), (3, [8, 16, 32, 48])]:
    model = Model(D)
    print(f"\n===== D = {D} (SO(3) colour, g = {G_YM}, c^2 w0 = {C2W0}, m_U = {M_U}, c_U = {C_U}, eta_A = {ETA_A}) =====")
    for name in (['corrected', 'v1.1'] if D == 3 else ['corrected']):
        print(f"--- scaling '{name}': finite-difference check of analytic link gradients (N = 6): max rel. dev "
              f"{fd_check(model, 6, name):.2e}")
        rows = []
        for N in Ns:
            a, err, cosp, rmsW, rmsM = run(model, N, name)
            rows.append((a, rmsW, rmsM, err))
            print(f"  N={N:4d} a={a:.5f} | rel.err(lattice dA/dt vs corrected (3.22')) = {err:.3e} | cos(lattice dA/dt, printed (3.22)) = {cosp:+.5f}"
                  f" | rms YM part {rmsW:.4e}, rms current part {rmsM:.4e}, ratio YM/current {rmsW/rmsM:.4e}", flush=True)
        rows = np.array(rows)
        if len(rows) >= 2:
            sl = lambda col: np.polyfit(np.log(rows[-2:, 0]), np.log(rows[-2:, col]), 1)[0]
            print(f"  local exponents (last two N): YM part ~ a^{sl(1):.3f}, current part ~ a^{sl(2):.3f}, "
                  f"ratio ~ a^{sl(1)-sl(2):.3f}, rel.err ~ a^{sl(3):.3f}")
