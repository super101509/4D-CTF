import numpy as np
rng = np.random.default_rng(7)
def cconv(a,b): return np.real(np.fft.ifft(np.fft.fft(a)*np.fft.fft(b)))
def ccorr(a,b): return np.real(np.fft.ifft(np.conj(np.fft.fft(a))*np.fft.fft(b)))
def jitter(f, deg=8.0):
    th = np.deg2rad(rng.uniform(-deg, deg))
    u = rng.normal(size=f.shape); u -= (u@f)/(f@f)*f; u /= np.linalg.norm(u)
    return np.cos(th)*f + np.sin(th)*np.linalg.norm(f)*u
def run(d, M=10, S=250, protocol='static'):
    R = rng.normal(size=(M,d)); R /= np.linalg.norm(R,axis=1,keepdims=True)
    F = rng.normal(size=(M,d)); F /= np.linalg.norm(F,axis=1,keepdims=True)
    perm = np.arange(M)              # role m holds filler perm[m]
    bound = [F[m].copy() for m in range(M)]   # actual vector bound at role m
    Phi = sum(cconv(R[m], bound[m]) for m in range(M))
    for _ in range(S):
        a, b = rng.choice(M, 2, replace=False)
        perm[a], perm[b] = perm[b], perm[a]
        if protocol == 'static':
            continue
        if protocol == 'exact_track':     # subtract exactly what was bound; add jittered clean fillers
            Phi -= cconv(R[a], bound[a]) + cconv(R[b], bound[b])
            bound[a], bound[b] = jitter(F[perm[a]]), jitter(F[perm[b]])
            Phi += cconv(R[a], bound[a]) + cconv(R[b], bound[b])
        elif protocol == 'clean_subtract':  # subtract clean fillers, add jittered ones -> residuals accumulate
            Phi -= cconv(R[a], F[perm[b]]) + cconv(R[b], F[perm[a]])
            Phi += cconv(R[a], jitter(F[perm[a]])) + cconv(R[b], jitter(F[perm[b]]))
        elif protocol == 'decode_rebind':   # read fillers via noisy unbinding, swap, rebind decoded vectors (+jitter)
            fa, fb = ccorr(R[a], Phi), ccorr(R[b], Phi)
            Phi -= cconv(R[a], fa) + cconv(R[b], fb)
            Phi += cconv(R[a], jitter(fb)) + cconv(R[b], jitter(fa))
    if protocol == 'static':
        Phi = sum(cconv(R[m], F[perm[m]]) for m in range(M))
    err = 0
    for q in range(M):
        fh = ccorr(R[q], Phi); err += (np.argmax(F@fh) != perm[q])
    return err/M
for d in [16, 128]:
    for p in ['static','exact_track','clean_subtract','decode_rebind']:
        T = 1000
        e = np.mean([run(d, protocol=p) for _ in range(T)])
        print(f"d={d:4d} protocol={p:15s}: per-query error after 250 swaps = {100*e:5.1f}%")
