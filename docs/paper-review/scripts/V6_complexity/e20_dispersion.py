import numpy as np
# (3.30): m w^2 + (B(k)+i*gamma) w - Omega0^2(k) = 0,  B(k) = sigma_s - 2*kappa*sin(k) (1D), Omega0^2 = Meff2 + 4 c2 w sin^2(k/2)
m, gam, c2, wgt, kap = 1.0, 1.5, 3.0, 1.0, 2.0
lam, h = 4.0, 1.42
sm = np.sort(np.roots([lam, 0, -lam, -h]).real)[0]
Meff2 = lam*(3*sm**2 - 1)   # curvature of V_eff at the metastable well
print("M_eff^2 = V''(s_-) =", Meff2, "(>0: medium is massive, so Prop 3.16(iii)'s massless limit does not apply)")
for k in [0.3, 1.0, 2.0]:
    out = []
    for kk in (k, -k):
        B = -2*kap*np.sin(kk); O2 = Meff2 + 4*c2*wgt*np.sin(kk/2)**2
        r = np.roots([m, B + 1j*gam, -O2])
        out.append(sorted(r, key=lambda z: z.real))
    print(f"k=+{k}: roots {np.round(out[0],4)} | k=-{k}: roots {np.round(out[1],4)} | Im parts equal: {np.allclose(sorted(np.imag(out[0])), sorted(np.imag(out[1])))}")
