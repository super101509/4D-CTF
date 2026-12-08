"""Referee check (chapter 2, Proposition 2.17(d)): FP32 replay of T2+NS regeneration from GATE-ADMISSIBLE states.

The theorist's FP32 replay (t2_adversarial.py) multiplies a boundary state that already has
||X^T X - I||_F = delta_inv = 1e-5 by (I + 4e-6 S), which gives ||X^T X - I||_F ~ 1.3e-5 > delta_inv: those
initial states would be REJECTED by Gate_in.  Here every initial state is built as X0 = Q0 H0,
H0 = (I + delta G)^{1/2}, ||G||_F = 1 (G isotropic = the gate-adversarial choice, or random), delta = 9.5e-6,
pushed along the ray Q0 = exp(t Omega_hat) up to the gate boundary Delta4(X0) <= 0.960 - eps4(16, 1e-5), then
rounded to FP32; Gate_in is re-checked on the FP32 values (exactly, in FP64) before the run, and the SAME rounded
state starts the FP64 and the FP32 run.

Reported per state and schedule: exit step in FP64, in FP32 with the exit test evaluated exactly on the FP32
matrix, and in FP32 with the exit test evaluated in FP32; final ||X^T X - I||_F of the FP32 run; decoding; and the
measured per-step implementation error of FP32 against the exact step from the same FP32 state,
   beta_hat = max_k max( d_F(polar X32_{k+1}, polar step64(X32_k)), |dperp_F diff|, |dperp_2 diff| ),
to be compared with the budgets of Theorem 2.15(iv).  Numerical evidence only: no rounding-error model is proved.
A last section measures the storage floor of the orthogonality defect: ||X^T X - I||_F of exactly orthogonal states on
the regeneration path (gate boundary, exit radius, near the crystal point) after rounding to FP32, FP16 and BF16
(BF16 = round-to-nearest-even of the upper 16 bits of FP32), compared with delta_inv = 1e-5.
Run: OMP_NUM_THREADS=1 python3 -I t2r_fp32.py   (prints only; well under a minute)
"""
import numpy as np
from scipy.linalg import expm

SQ2 = np.sqrt(2.0)
MU = 8.0
DINV = 1e-5
rng = np.random.default_rng(99)


def eps4(d, dl):
    M = np.sqrt(1 + dl)
    return np.sqrt(d) * (1 + M + M ** 2 + M ** 3) * dl / (1 + np.sqrt(1 - dl))


THR = 0.960 - eps4(16, DINV)
SCHED = {"v2.0": [(241, 0.0025), (58, 0.020), (10, 0.045)], "3-shell": [(10, 0.007), (14, 0.015), (9, 0.045)]}


def h_of(k, sched):
    acc = 0
    for n, h in sched:
        acc += n
        if k < acc:
            return h
    return sched[-1][1]


def skew(M):
    return 0.5 * (M - M.T)


def polar(X):
    U, _, Vt = np.linalg.svd(X.astype(np.float64))
    return U @ Vt


def dF(U, V):
    w = np.linalg.eigvals(U.T @ V)
    return float(np.sqrt(np.sum(np.angle(w) ** 2)))


def D4(X):
    X = X.astype(np.float64)
    return X.shape[0] - float(np.sum(X ** 4))


def D4_32(X):
    X = X.astype(np.float32)
    return float(np.float32(X.shape[0]) - np.sum(X ** 4, dtype=np.float32))


def dperp(X):
    X = X.astype(np.float64)
    G = X.T @ X - np.eye(X.shape[0])
    return float(np.linalg.norm(G)), float(np.linalg.norm(G, 2))


def step(X, h, dtype):
    X = X.astype(dtype)
    I = np.eye(X.shape[0], dtype=dtype)
    A = dtype(h * MU) * skew(X.T @ X ** 3)
    Y = X @ (I + A + dtype(0.5) * (A @ A))
    return (dtype(0.5) * Y @ (dtype(3.0) * I - Y.T @ Y)).astype(dtype)


def gate_in(X):
    a, _ = dperp(X)
    return np.linalg.det(X.astype(np.float64)) > 0 and a <= DINV and D4(X) <= THR


def boundary(Om, G, delta=9.5e-6):
    d = Om.shape[0]
    w, V = np.linalg.eigh(np.eye(d) + delta * G)
    H = (V * np.sqrt(w)) @ V.T
    f = lambda t: D4(expm(t * Om) @ H) - (THR - 2e-6)
    ts = np.linspace(0.0, 1.15, 231)
    k = next(i for i, t in enumerate(ts) if f(t) > 0)
    lo, hi = ts[k - 1], ts[k]
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(mid) <= 0 else (lo, mid)
    for shrink in range(50):
        X0 = (expm(lo * (1 - 1e-6 * shrink) * Om) @ H).astype(np.float32)
        if gate_in(X0):
            return X0
    return None


def run(X0, sched, dtype, test32=False, kmax=400):
    X = X0.astype(dtype)
    bmax = 0.0
    for k in range(kmax):
        if (D4_32(X) if test32 else D4(X)) <= 0.413:
            return k, X, bmax
        h = h_of(k, sched)
        X1 = step(X, h, dtype)
        if dtype is np.float32:
            Xe = step(X.astype(np.float64), h, np.float64)          # exact step from the same FP32 state
            a1, b1 = dperp(X1)
            a2, b2 = dperp(Xe)
            bmax = max(bmax, dF(polar(X1), polar(Xe)), abs(a1 - a2), abs(b1 - b2))
        X = X1
    return None, X, bmax


def directions(d):
    out = []
    J = np.zeros((d, d)); J[1, 0], J[0, 1] = 1 / SQ2, -1 / SQ2
    out.append(("coordinate plane", J))
    u = np.zeros(d); u[0] = u[1] = 1 / SQ2
    v = np.zeros(d); v[2] = 1.0
    out.append(("oblique plane", (np.outer(v, u) - np.outer(u, v)) / SQ2))
    J3 = np.zeros((d, d))
    for (p, q) in [(0, 1), (2, 3), (4, 5)]:
        J3[q, p], J3[p, q] = 1.0, -1.0
    out.append(("3-plane equiangular", J3 / np.linalg.norm(J3)))
    for i in range(6):
        A = rng.standard_normal((d, d)); A = A - A.T
        out.append((f"Haar-random #{i}", A / np.linalg.norm(A)))
    return out


print(f"gate threshold 0.960 - eps4(16, 1e-5) = {THR:.8f}; initial Gram defect 9.5e-6 (then FP32 rounding)")
summary = {}
for d in [8, 16]:
    for gname in ["isotropic", "random"]:
        for lab, Om in directions(d):
            if gname == "isotropic":
                G = np.eye(d) / np.sqrt(d)
            else:
                G = rng.standard_normal((d, d)); G = 0.5 * (G + G.T); G /= np.linalg.norm(G)
            X0 = boundary(Om, G)
            if X0 is None:
                print(f"d={d} {gname} {lab}: no admissible FP32 boundary state found")
                continue
            dp0, _ = dperp(X0)
            for sn, sc in SCHED.items():
                k64, X64, _ = run(X0, sc, np.float64)
                k32, X32, bh = run(X0, sc, np.float32)
                k32b, _, _ = run(X0, sc, np.float32, test32=True)
                fin, fin2 = dperp(X32)
                dec_ok = bool(np.array_equal(np.round(X32.astype(np.float64)), np.eye(d)))
                key = (d, sn)
                s = summary.setdefault(key, dict(k64=0, k32=0, k32b=0, mism=0, fin_min=1, fin_max=0, b=0, dec=True, n=0))
                s['k64'] = max(s['k64'], k64); s['k32'] = max(s['k32'], k32); s['k32b'] = max(s['k32b'], k32b)
                s['mism'] += int(k64 != k32) + int(k32 != k32b)
                s['fin_min'] = min(s['fin_min'], fin); s['fin_max'] = max(s['fin_max'], fin)
                s['b'] = max(s['b'], bh); s['dec'] = s['dec'] and dec_ok; s['n'] += 1
                if lab in ("coordinate plane", "3-plane equiangular"):
                    print(f"d={d:2d} {gname:9s} {lab:20s} {sn:7s}: Delta4(X0)={D4(X0):.7f} dperp(X0)={dp0:.3e}"
                          f" exit FP64 {k64} / FP32 {k32} / FP32-test {k32b}; final dperp_F(FP32) = {fin:.2e};"
                          f" beta_hat = {bh:.2e}; decode ok: {dec_ok}")
print("\nsummary over all admissible boundary states (9 directions x 2 off-manifold types per d):")
for (d, sn), s in summary.items():
    print(f"d={d:2d} {sn:7s}: {s['n']} states; worst exit FP64 {s['k64']}, FP32 {s['k32']}, FP32-test {s['k32b']};"
          f" exit-step mismatches {s['mism']}; final dperp_F(FP32) in [{s['fin_min']:.2e}, {s['fin_max']:.2e}];"
          f" max per-step beta_hat = {s['b']:.2e}; all decoded correctly: {s['dec']}")


# ---------------------------------------------------------------------------------------------------------------
def to_bf16(X):
    b = np.ascontiguousarray(X, dtype=np.float32).view(np.uint32).astype(np.uint64)
    b = ((b + 0x7FFF + ((b >> 16) & 1)) & 0xFFFF0000).astype(np.uint32)
    return b.view(np.float32)


print("\nstorage floor of ||X^T X - I||_F for exactly orthogonal states rounded to a storage format"
      " (40 Haar-random directions per radius; delta_inv = 1e-5; unit roundoff u: FP32 2^-24, FP16 2^-11, BF16 2^-8):")
for d in [8, 16]:
    for rad, lab in [(0.968, "gate boundary s=0.968"), (0.4936, "exit radius s=0.4936"), (0.05, "near crystal s=0.05")]:
        out = {}
        for fmt, cast in [("FP32", lambda X: X.astype(np.float32)), ("FP16", lambda X: X.astype(np.float16)),
                          ("BF16", to_bf16)]:
            vals = []
            for i in range(40):
                A = rng.standard_normal((d, d)); A = A - A.T; A /= np.linalg.norm(A)
                Q = expm(rad * A)
                vals.append(dperp(cast(Q))[0])
            out[fmt] = (min(vals), max(vals))
        print(f"d={d:2d} {lab:22s}: " + "; ".join(f"{k} dperp in [{a:.2e}, {b:.2e}]" for k, (a, b) in out.items())
              + f";  states passing dperp <= 1e-5: FP32 {'all' if out['FP32'][1] <= DINV else 'not all'},"
                f" FP16 {'none' if out['FP16'][0] > DINV else 'some'}, BF16 {'none' if out['BF16'][0] > DINV else 'some'}")
