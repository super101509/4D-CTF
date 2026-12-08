"""Toy two-sector lattice model for chapter 7 (dissipation and integrators).

Periodic L x L grid, two sectors on every site and edge:
  comp: d-dim field, quartic Higgs, gated strain w(q)=wmin+dw*sigmoid(q), KL gate prior,
        Wilson plaquette energy, dynamic SO(d) links
  mem : d-dim field, quartic Higgs, Psi_R-saturated strain, l4 crystal potential, dynamic SO(d) links
Gyroscopic operator G(U) = on-site skew Omega_i + antisymmetric chiral flux kappa_e U_e.
Masses / damping are block scalars per sector.
Link convention: U[e] with e = (site s, direction dir) transports from s+dir to s (U_{s, s+dir}).
"""
import numpy as np


def sigm(q):
    return 1.0 / (1.0 + np.exp(-q))


class Toy:
    def __init__(self, L=4, d=3, seed=0, kappa_scale=1.5, omega_scale=1.0, **kw):
        self.L, self.d = L, d
        n = L * L
        self.n = n
        self.rng = np.random.default_rng(seed)
        P = dict(lam_c=1.0, al_c=0.2, lam_m=1.0, al_m=0.3, c2=1.0, wmin=0.2, dw=1.0, muw=0.3, p0=0.5,
                 beta=0.3, cm2=1.0, wm=0.5, R=1.5, mud=2.0, m_c=1.0, m_m=2.0, g_c=0.3, g_m=0.2,
                 eta_q=0.5, eta_U=0.5)
        P.update(kw)
        self.P = P
        sites = np.arange(n)
        xs, ys = sites // L, sites % L
        self.src = np.repeat(sites, 2)
        nbx = ((xs + 1) % L) * L + ys
        nby = xs * L + (ys + 1) % L
        self.nb = np.empty(2 * n, int)
        self.nb[0::2] = nbx
        self.nb[1::2] = nby
        self.ne = 2 * n
        # plaquettes: links (v0,x) (v1,y) (v3,x) (v0,y)
        v0 = sites
        v1 = nbx
        v3 = nby
        self.pl = np.stack([2 * v0, 2 * v1 + 1, 2 * v3, 2 * v0 + 1], 1)  # e0x, e1y, e3x, e0y
        rng = self.rng
        self.kap_c = kappa_scale * rng.standard_normal(self.ne)
        self.kap_m = kappa_scale * rng.standard_normal(self.ne)
        A = rng.standard_normal((n, d, d))
        self.Om_c = omega_scale * (A - A.transpose(0, 2, 1)) / 2
        A = rng.standard_normal((n, d, d))
        self.Om_m = omega_scale * (A - A.transpose(0, 2, 1)) / 2
        self.mass = np.concatenate([np.full(n * d, P["m_c"]), np.full(n * d, P["m_m"])])
        self.gam = np.concatenate([np.full(n * d, P["g_c"]), np.full(n * d, P["g_m"])])

    # ------------------------------------------------------------------ state helpers
    def random_state(self, noise_U=0.35, seed=None):
        rng = self.rng if seed is None else np.random.default_rng(seed)
        n, d, ne = self.n, self.d, self.ne
        phi = rng.standard_normal(2 * n * d) * 0.8
        v = rng.standard_normal(2 * n * d) * 0.5
        q = rng.standard_normal(ne)
        Uc = np.empty((ne, d, d))
        Um = np.empty((ne, d, d))
        for e in range(ne):
            A = rng.standard_normal((d, d))
            Q, R = np.linalg.qr(A)
            Q = Q * np.sign(np.diag(R))
            if np.linalg.det(Q) < 0:
                Q[:, 0] *= -1
            Uc[e] = Q
            B = rng.standard_normal((d, d)) * noise_U
            Um[e] = expm_skew((B - B.T) / 2)
        return dict(phi=phi, v=v, q=q, Uc=Uc, Um=Um)

    def split(self, phi):
        n, d = self.n, self.d
        return phi[:n * d].reshape(n, d), phi[n * d:].reshape(n, d)

    # ------------------------------------------------------------------ energy
    def psi(self, X):
        R = self.P["R"]
        s = np.sqrt(R * R + np.sum(X * X, 1))
        return R * X / s[:, None], s

    def energy_terms(self, phi, q, Uc, Um):
        P = self.P
        d = self.d
        pc, pm = self.split(phi)
        i, j = self.src, self.nb
        nc = np.sum(pc * pc, 1)
        nm = np.sum(pm * pm, 1)
        E_h = np.sum(P["lam_c"] / 4 * (nc - 1) ** 2 + P["al_c"] / 2 * nc) + \
            np.sum(P["lam_m"] / 4 * (nm - 1) ** 2 + P["al_m"] / 2 * nm)
        w = P["wmin"] + P["dw"] * sigm(q)
        r = pc[i] - np.einsum("eab,eb->ea", Uc, pc[j])
        E_s = 0.5 * P["c2"] * np.sum(w * np.sum(r * r, 1))
        p = sigm(q)
        p0 = P["p0"]
        E_g = P["muw"] * np.sum(p * np.log(p / p0) + (1 - p) * np.log((1 - p) / (1 - p0)))
        e0x, e1y, e3x, e0y = self.pl.T
        H = Uc[e0y] @ Uc[e3x] @ np.transpose(Uc[e1y], (0, 2, 1)) @ np.transpose(Uc[e0x], (0, 2, 1))
        E_ym = P["beta"] * np.sum(d - np.trace(H, axis1=1, axis2=2))
        Pm, _ = self.psi(pm)
        rm = Pm[i] - np.einsum("eab,eb->ea", Um, Pm[j])
        E_ms = 0.5 * P["cm2"] * P["wm"] * np.sum(rm * rm)
        E_d = P["mud"] / 4 * np.sum(d - np.sum(Um ** 4, axis=(1, 2)))
        return dict(higgs=E_h, strain=E_s, gate=E_g, ym=E_ym, memstrain=E_ms, disc=E_d)

    def energy(self, phi, q, Uc, Um):
        return sum(self.energy_terms(phi, q, Uc, Um).values())

    def grad(self, phi, q, Uc, Um):
        """Euclidean gradients (phi, q, Uc, Um)."""
        P = self.P
        pc, pm = self.split(phi)
        i, j = self.src, self.nb
        gc = (P["lam_c"] * (np.sum(pc * pc, 1) - 1))[:, None] * pc + P["al_c"] * pc
        gm = (P["lam_m"] * (np.sum(pm * pm, 1) - 1))[:, None] * pm + P["al_m"] * pm
        sq = sigm(q)
        w = P["wmin"] + P["dw"] * sq
        Ujc = np.einsum("eab,eb->ea", Uc, pc[j])
        r = pc[i] - Ujc
        np.add.at(gc, i, P["c2"] * w[:, None] * r)
        np.add.at(gc, j, -P["c2"] * w[:, None] * np.einsum("eba,eb->ea", Uc, r))
        ds = sq * (1 - sq)
        gq = 0.5 * P["c2"] * P["dw"] * ds * np.sum(r * r, 1) + \
            P["muw"] * ds * (q - np.log(P["p0"] / (1 - P["p0"])))
        GUc = -P["c2"] * w[:, None, None] * r[:, :, None] * pc[j][:, None, :]
        # Wilson
        e0x, e1y, e3x, e0y = self.pl.T
        A0y, A3x = Uc[e0y], Uc[e3x]
        A1yT = np.transpose(Uc[e1y], (0, 2, 1))
        A0xT = np.transpose(Uc[e0x], (0, 2, 1))
        b = P["beta"]
        # d(-b tr H)/dX for each occurrence
        B = A3x @ A1yT @ A0xT                     # H = X B, X = U0y
        np.add.at(GUc, e0y, -b * np.transpose(B, (0, 2, 1)))
        Aa = A0y
        Bb = A1yT @ A0xT                            # H = A X B, X = U3x
        np.add.at(GUc, e3x, -b * np.transpose(Aa, (0, 2, 1)) @ np.transpose(Bb, (0, 2, 1)))
        Aa = A0y @ A3x
        Bb = A0xT                                   # H = A X^T B, X = U1y -> dX = B A
        np.add.at(GUc, e1y, -b * Bb @ Aa)
        Aa = A0y @ A3x @ A1yT                       # H = A X^T, X = U0x -> dX = A
        np.add.at(GUc, e0x, -b * Aa)
        # mem saturated strain
        R = P["R"]
        Pm, s = self.psi(pm)
        rm = Pm[i] - np.einsum("eab,eb->ea", Um, Pm[j])
        k = P["cm2"] * P["wm"]
        gP = np.zeros_like(pm)
        np.add.at(gP, i, k * rm)
        np.add.at(gP, j, -k * np.einsum("eba,eb->ea", Um, rm))
        # D psi = (R/s)(I - x x^T / s^2), symmetric
        gm += (R / s)[:, None] * (gP - pm * (np.sum(pm * gP, 1) / s ** 2)[:, None])
        GUm = -k * rm[:, :, None] * Pm[j][:, None, :] - P["mud"] * Um ** 3
        return np.concatenate([gc.ravel(), gm.ravel()]), gq, GUc, GUm

    def grad_phi(self, phi, q, Uc, Um):
        return self.grad(phi, q, Uc, Um)[0]

    # ------------------------------------------------------------------ gyroscope
    def G_apply(self, v, Uc, Um):
        n, d = self.n, self.d
        vc, vm = self.split(v)
        i, j = self.src, self.nb
        oc = np.einsum("nab,nb->na", self.Om_c, vc)
        om = np.einsum("nab,nb->na", self.Om_m, vm)
        np.add.at(oc, i, self.kap_c[:, None] * np.einsum("eab,eb->ea", Uc, vc[j]))
        np.add.at(oc, j, -self.kap_c[:, None] * np.einsum("eba,eb->ea", Uc, vc[i]))
        np.add.at(om, i, self.kap_m[:, None] * np.einsum("eab,eb->ea", Um, vm[j]))
        np.add.at(om, j, -self.kap_m[:, None] * np.einsum("eba,eb->ea", Um, vm[i]))
        return np.concatenate([oc.ravel(), om.ravel()])

    def G_dense(self, Uc, Um):
        N = 2 * self.n * self.d
        G = np.zeros((N, N))
        I = np.eye(N)
        for k in range(N):
            G[:, k] = self.G_apply(I[:, k], Uc, Um)
        return G

    def G_matrix(self, Uc, Um):
        """Dense G(U) assembled blockwise (same operator as G_apply)."""
        n, d = self.n, self.d
        N = 2 * n * d
        G = np.zeros((N, N))
        for off, Om, U, kap in ((0, self.Om_c, Uc, self.kap_c), (n * d, self.Om_m, Um, self.kap_m)):
            for s_ in range(n):
                a = off + s_ * d
                G[a:a + d, a:a + d] += Om[s_]
            for e in range(self.ne):
                a = off + self.src[e] * d
                b = off + self.nb[e] * d
                G[a:a + d, b:b + d] += kap[e] * U[e]
                G[b:b + d, a:a + d] -= kap[e] * U[e].T
        return G

    def gyro_rotate(self, v, Uc, Um, t, reverse=False):
        """Exact K-preserving explicit rotation exp(t * M^{-1/2} G M^{-1/2}) split over on-site
        blocks and edges (each edge factor in closed form).  Works on tilde-v = M^{1/2} v."""
        n, d = self.n, self.d
        sm = np.sqrt(self.mass)
        vt = (sm * v).copy()
        vc, vm = vt[:n * d].reshape(n, d), vt[n * d:].reshape(n, d)
        mc, mm = self.P["m_c"], self.P["m_m"]
        def onsite():
            for arr, Om, m in ((vc, self.Om_c, mc), (vm, self.Om_m, mm)):
                for s_ in range(n):
                    arr[s_] = expm_skew(t * Om[s_] / m) @ arr[s_]
        if not reverse:
            onsite()
        # edges, in a fixed order (any order preserves K exactly); reverse=True gives the adjoint order
        order = range(self.ne - 1, -1, -1) if reverse else range(self.ne)
        for arr, U, kap, m in ((vc, Uc, self.kap_c, mc), (vm, Um, self.kap_m, mm)):
            for e in order:
                a, b = self.src[e], self.nb[e]
                om = kap[e] / m          # equal masses within a sector
                c_, s_ = np.cos(om * t), np.sin(om * t)
                xa, xb = arr[a].copy(), arr[b].copy()
                arr[a] = c_ * xa + s_ * (U[e] @ xb)
                arr[b] = c_ * xb - s_ * (U[e].T @ xa)
        if reverse:
            onsite()
        return np.concatenate([vc.ravel(), vm.ravel()]) / sm

    # ------------------------------------------------------------------ Lyapunov
    def lyap(self, st):
        return 0.5 * np.sum(self.mass * st["v"] ** 2) + self.energy(st["phi"], st["q"], st["Uc"], st["Um"])

    def riem(self, U, GU):
        Om = 0.5 * (np.transpose(U, (0, 2, 1)) @ GU - np.transpose(GU, (0, 2, 1)) @ U)
        return Om  # grad = U Om, |grad|_F = |Om|_F


def expm_skew(A):
    """exp of a small skew matrix via eigen-decomposition of the Hermitian iA (exact orthogonal)."""
    w, V = np.linalg.eigh(1j * A)
    return np.real(V @ np.diag(np.exp(-1j * w)) @ V.conj().T)


def hat3(w):
    """(...,3) -> (...,3,3) skew matrices."""
    A = np.zeros(w.shape[:-1] + (3, 3))
    A[..., 0, 1], A[..., 0, 2], A[..., 1, 2] = -w[..., 2], w[..., 1], -w[..., 0]
    A[..., 1, 0], A[..., 2, 0], A[..., 2, 1] = w[..., 2], -w[..., 1], w[..., 0]
    return A


def vee3(A):
    return np.stack([A[..., 2, 1], A[..., 0, 2], A[..., 1, 0]], -1)


def expm_so3(A):
    """Batch Rodrigues formula for skew 3x3 matrices (exactly orthogonal up to rounding)."""
    w = vee3(A)
    th = np.sqrt(np.sum(w * w, -1))[..., None, None]
    small = th < 1e-8
    ths = np.where(small, 1.0, th)
    a = np.where(small, 1.0 - th ** 2 / 6, np.sin(ths) / ths)
    b = np.where(small, 0.5 - th ** 2 / 24, (1 - np.cos(ths)) / ths ** 2)
    return np.eye(3) + a * A + b * (A @ A)


def skewb(X):
    return 0.5 * (X - np.swapaxes(X, -1, -2))


def selftest():
    T = Toy(L=4, d=3, seed=1)
    st = T.random_state(seed=2)
    phi, q, Uc, Um = st["phi"], st["q"], st["Uc"], st["Um"]
    gphi, gq, GUc, GUm = T.grad(phi, q, Uc, Um)
    rng = np.random.default_rng(3)
    dphi = rng.standard_normal(phi.shape)
    dq = rng.standard_normal(q.shape)
    Xc = hat3(rng.standard_normal((T.ne, 3)))
    Xm = hat3(rng.standard_normal((T.ne, 3)))
    an = gphi @ dphi + gq @ dq + np.sum(GUc * (Uc @ Xc)) + np.sum(GUm * (Um @ Xm))
    s = 1e-5
    Ep = T.energy(phi + s * dphi, q + s * dq, Uc @ expm_so3(s * Xc), Um @ expm_so3(s * Xm))
    Em = T.energy(phi - s * dphi, q - s * dq, Uc @ expm_so3(-s * Xc), Um @ expm_so3(-s * Xm))
    fd = (Ep - Em) / (2 * s)
    G = T.G_dense(Uc, Um)
    print(f"toy self-test: directional derivative analytic {an:.10f} vs FD {fd:.10f} (rel {abs(an - fd) / abs(fd):.2e});"
          f" ||G+G^T||_max = {np.abs(G + G.T).max():.1e}")
    v = st["v"]
    K0 = 0.5 * np.sum(T.mass * v * v)
    v2 = T.gyro_rotate(v, Uc, Um, 0.7)
    print(f"toy self-test: explicit edge-split gyro rotation |dK|/K = {abs(0.5 * np.sum(T.mass * v2 * v2) - K0) / K0:.1e}")


if __name__ == "__main__":
    selftest()
