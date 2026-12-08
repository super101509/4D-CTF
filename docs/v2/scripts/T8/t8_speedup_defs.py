"""Chapter 8, Sections 8.1 / 8.7: speedup definitions, classification of the v2.0 numbers, consistency checks
against v1.1 Table 4 (Mode I, per-cycle rates) and Table 11 (Mode II, iteration counts), work normalisation
(re-implementation of the review's d18 work model), and the scope of v1.1 Thm 4.8(2).
Run: OMP_NUM_THREADS=1 python3 -I t8_speedup_defs.py
"""
import numpy as np

OMEGA, DELTA = 0.14, 0.01
rho_bare = (1 - OMEGA * DELTA) ** 4
lnb = np.log(rho_bare)
kcyc = lambda r: np.log(r) / lnb
rho_of = lambda k: np.exp(k * lnb)
print(f"rho_bare = (1-0.14*0.01)^4 = {rho_bare:.6f};  kappa_cyc(rho) = ln rho / ln rho_bare = {1/lnb:.4f} * ln rho")

# ---------------- v1.1 Table 4 (transcribed in reader-notes D, sec. 3.7) ----------------
T4 = [  # regime, L, levels, rho_2G, rho_W, printed speedup
    ('flat', '8-64', None, (0.377, 0.449), (0.488, 0.662), (73.7, 110.8)),
    ('scrambled flat', 8, 3, 0.374, 0.535, 111.6), ('scrambled flat', 64, 6, 0.446, 0.670, 71.5),
    ('uniform pi', 8, 3, 0.397, 0.447, 143.6), ('uniform pi', 16, 4, 0.443, 0.540, 109.9),
    ('uniform pi', 32, 5, 0.528, 0.625, 84.0), ('uniform pi', 64, 6, 0.439, 0.564, 102.3),
    ('scrambled pi', 8, 3, 0.397, 0.447, 143.5), ('scrambled pi', 16, 4, 0.443, 0.541, 109.7),
    ('scrambled pi', 32, 5, 0.446, 0.570, 100.2), ('scrambled pi', 64, 6, 0.440, 0.565, 101.8),
    ('domain wall', 16, 4, 0.436, 0.653, 76.0), ('domain wall', 32, 5, 0.456, 0.761, 48.8),
    ('rough 0.25', 16, 4, 0.466, 0.662, 73.5), ('rough 0.25', 32, 5, 0.488, 0.692, 65.8),
    ('rough 0.60', 16, 4, 0.660, 0.745, 52.4), ('rough 0.60', 32, 5, 0.741, 0.804, 39.0),
    ('haar glass', '8-32', None, (0.689, 0.729), (0.708, 0.775), (45.5, 61.5)),
]
print("\n=== v1.1 Table 4: recomputed kappa_cyc = ln rho_W / ln rho_bare ===")
for reg, L, lv, r2, rw, s in T4:
    if isinstance(rw, tuple):
        print(f"  {reg:15s} L={L!s:5s} rho_W {rw[0]:.3f}..{rw[1]:.3f} -> {kcyc(rw[1]):6.1f}..{kcyc(rw[0]):6.1f}x   printed {s[0]}..{s[1]}x"
              + ("   <-- INCONSISTENT (min rho_W implies max speedup)" if abs(kcyc(rw[0]) - s[1]) > 1 else ""))
    else:
        print(f"  {reg:15s} L={L!s:5s} rho_2G={r2:.3f} rho_W={rw:.3f} -> {kcyc(rw):6.1f}x   printed {s}x")

# ---------------- D14: static / 1-slot must be 1.00x ----------------
print("\n=== D14: any block-rank-d_h (1-slot or static) prolongator on pi-flux ===")
lb = 2 * rho_bare - 1
print(f"  Theorem 8.9 (Xu-Zikatanov + block Gram (4/L^2) I): rho_TG >= 2 rho_bare - 1 = {lb:.6f}"
      f" (linearised 1 - 8 omega delta = {1 - 8 * OMEGA * DELTA:.6f})  ->  kappa_cyc <= {kcyc(lb):.4f}x;"
      f" exact (converged 1-slot / Landau-gauge static) rho = rho_bare -> 1.000x (t8_twogrid_bounds.py)")
for v in [0.949, 0.953, 0.965, 0.976, 0.980]:
    print(f"  Table 4 rho_Stat/rho_1-Slot entry {v:.3f} would mean {kcyc(v):.2f}x  (impossible as an asymptotic rate)")

# ---------------- work model (re-implementation of review script d18_work.py) ----------------
def wcycle_work(L, nnz_fine, nnz_coarse=40, nnzP0=8, nnzPc=8, dh=4, nc=8):
    """Multiply-adds per W-cycle (gamma=2) / per fine matvec. Levels L, L/2, ..., 2 (coarsest 2x2 sites, direct solve).
    Per visit of a non-coarsest level: 4 smoothing + 1 residual matvec + restriction + prolongation."""
    Z = int(round(np.log2(L)))
    n = [dh * L * L] + [nc * (L >> z) ** 2 for z in range(1, Z)]
    nnzA = [n[0] * nnz_fine] + [nnz_coarse * n[z] for z in range(1, Z)]
    nnzP = [nnzP0 * n[0]] + [nnzPc * n[z] for z in range(1, Z - 1)]
    visit = [5 * nnzA[z] + 2 * nnzP[z] for z in range(Z - 1)]
    W = sum(2 ** z * visit[z] for z in range(Z - 1)) + 2 ** (Z - 1) * n[Z - 1] ** 2
    return W / nnzA[0], W / visit[0], W / (4 * nnzA[0])


print("\n=== work normalisation: kappa_work = kappa_cyc * W_bare / W_W ===")
print("  units: W in fine matvecs; also in fine-level visits (4 smooth + 1 residual + R + P), and per 4-sweep bare step")
print("  generic   : dense 8x8 coarse blocks (40 nnz/row), dense block-QR P (8 nnz/row); fine 5 nnz/row (uniform Landau) or 17 (scrambled)")
print("  canonical : uniform pi-flux in the canonical basis (Lemma 8.4 + Remark 8.8: A_1 = (delta + Delta/(2sqrt2)) (x) I_8): coarse 5 nnz/row,")
print("              P_0 = P_canon (x) I_4 (2 nnz/row), flat aggregation below (1 nnz/row)")
rows = {}
for L, ku, ks in [(8, 143.6, 143.5), (16, 109.9, 109.7), (32, 84.0, 100.2), (64, 102.3, 101.8)]:
    wu, wuv, wu4 = wcycle_work(L, 5)
    ws, wsv, ws4 = wcycle_work(L, 17)
    wa, wav, wa4 = wcycle_work(L, 5, nnz_coarse=5, nnzP0=2, nnzPc=1)
    rows[L] = (wu4, ws4, wa4)
    print(f"  L={L:3d}: uniform generic {wu:5.1f} matvecs = {wuv:5.2f} visits = x{wu4:5.2f} bare -> kappa_work={ku/wu4:5.1f}x | "
          f"scrambled {ws:5.1f} = {wsv:4.2f} visits = x{ws4:4.2f} -> {ks/ws4:5.1f}x | uniform canonical {wa:5.1f} = x{wa4:4.2f} -> {ku/wa4:5.1f}x")

# ---------------- Table 11 (Mode II): iteration ratio vs per-cycle ratio ----------------
print("\n=== v1.1 Table 11 (Mode II): kappa_it = Bare/Iters vs kappa_cyc(rho_MG) ===")
T11 = [('flat L=16 static', 0.484, 20, 2765), ('flat L=16 Tier-1', 0.501, 21, 2765), ('flat L=16 Tier-2 8v', 0.451, 18, 2765),
       ('DW L=8 Tier-1', 0.472, 19, 2762), ('DW L=8 Tier-2', 0.432, 17, 2762), ('DW L=16 Tier-1', 0.571, 25, 2759),
       ('DW L=16 Tier-2', 0.511, 21, 2759), ('pi L=8 Over-QR12', 0.368, 14, 1956), ('pi L=16 Over-QR12', 0.451, 18, 1956),
       ('pi L=20 Over-QR12', 0.614, 29, 1956), ('pi 3-grid 12v', 0.711, 41, 1956), ('haar Tier-2 (rho .828)', 0.828, 74, 2412),
       ('haar Tier-2 (rho .871)', 0.871, 100, 2412)]
for name, r, it, bare in T11:
    ki = bare / it; kc = kcyc(r)
    print(f"  {name:24s} rho_MG={r:.3f}: kappa_it={ki:6.1f}x  kappa_cyc={kc:6.1f}x  ratio={ki/kc:.3f}")
print("  bare iteration counts 1956-2765 vs ln(1e-6)/ln(rho_bare) = %.0f (4-sweep Richardson): baseline solver unspecified" % (np.log(1e-6) / lnb))

# ---------------- v2.0 numbers ----------------
print("\n=== v2.0 numbers: implied quantities ===")
for k in [84.0, 83.6, 143.5, 143.6]:
    print(f"  kappa_cyc = {k:6.1f}x  <->  rho_W = {rho_of(k):.4f}")
r = 0.4636
print(f"  rho_W = {r} (after drift)  <->  kappa_cyc = {kcyc(r):.1f}x   (cold Table 4: L=8 0.447 -> 143.6x, L=16 0.540 -> 109.9x)")
print(f"  Haar glass '24-61x' = Table 11 Mode II kappa_it 24.1-32.3x  U  Table 4 Mode I kappa_cyc 45.5-61.5x (two definitions)")
print(f"  scrambled 83.6x with generic-work ratios: L=32 -> {83.6/rows[32][1]:.1f}x, L=64 -> {83.6/rows[64][1]:.1f}x work-normalised;"
      f" uniform 84.0x (L=32): generic {84.0/rows[32][0]:.1f}x, canonical {84.0/rows[32][2]:.1f}x")

# ---------------- Thm 4.8(2) scope ----------------
print("\n=== v1.1 Thm 4.8(2): claimed rho_2G 0.44-0.49, rho_W 0.54-0.69, 66-143x for flat/scr.flat/pi/DW/rough<=0.3 ===")
viol = []
for reg, L, lv, r2, rw, s in T4:
    if reg in ('rough 0.60', 'haar glass'):
        continue
    r2s = r2 if isinstance(r2, tuple) else (r2, r2)
    rws = rw if isinstance(rw, tuple) else (rw, rw)
    ss = s if isinstance(s, tuple) else (s, s)
    bad = []
    if r2s[0] < 0.44 - 1e-9 or r2s[1] > 0.49 + 1e-9: bad.append(f"rho_2G {r2}")
    if rws[0] < 0.54 - 1e-9 or rws[1] > 0.69 + 1e-9: bad.append(f"rho_W {rw}")
    if ss[0] < 66 - 1e-9 or ss[1] > 143 + 1e-9: bad.append(f"speedup {s}")
    if bad:
        viol.append((reg, L, bad))
for v in viol:
    print(f"  outside claimed ranges: {v[0]:15s} L={v[1]!s:5s} " + "; ".join(v[2]))
all_r2 = [x for reg, L, lv, r2, rw, s in T4 if reg not in ('rough 0.60', 'haar glass') for x in (r2 if isinstance(r2, tuple) else (r2,))]
all_rw = [x for reg, L, lv, r2, rw, s in T4 if reg not in ('rough 0.60', 'haar glass') for x in (rw if isinstance(rw, tuple) else (rw,))]
all_s = [x for reg, L, lv, r2, rw, s in T4 if reg not in ('rough 0.60', 'haar glass') for x in (s if isinstance(s, tuple) else (s,))]
print(f"  actual ranges over the claimed class: rho_2G {min(all_r2):.3f}-{max(all_r2):.3f}, rho_W {min(all_rw):.3f}-{max(all_rw):.3f},"
      f" printed speedup {min(all_s):.1f}-{max(all_s):.1f}x")
