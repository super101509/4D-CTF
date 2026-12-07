import numpy as np
rng = np.random.default_rng(1)
def cconv(a,b): return np.real(np.fft.ifft(np.fft.fft(a)*np.fft.fft(b)))
def ccorr(a,b): return np.real(np.fft.ifft(np.conj(np.fft.fft(a))*np.fft.fft(b)))  # a ⊛^-1 approx (involution) applied to b
def inv_exact(a):
    return np.real(np.fft.ifft(1/np.fft.fft(a)))
def trial(d, M, mode='approx', unit=False, cos=False):
    R = rng.normal(0, 1/np.sqrt(d), (M,d)); F = rng.normal(0, 1/np.sqrt(d), (M,d))
    if unit:
        R /= np.linalg.norm(R,axis=1,keepdims=True); F /= np.linalg.norm(F,axis=1,keepdims=True)
    Phi = sum(cconv(R[m],F[m]) for m in range(M))
    errs = 0; pair_err = 0; pairs = 0
    for q in range(M):
        if mode=='approx': fh = ccorr(R[q], Phi)
        else: fh = cconv(inv_exact(R[q]), Phi)
        sc = F@fh
        if cos: sc = sc/np.linalg.norm(F,axis=1)
        errs += (np.argmax(sc)!=q)
        pair_err += np.sum(sc[np.arange(M)!=q] > sc[q]); pairs += M-1
    return errs/M, pair_err/pairs
for unit in [False, True]:
  for mode in ['approx','exact']:
    for d in [16,32,64,128]:
        T = 4000
        out = np.array([trial(d,10,mode,unit) for _ in range(T)])
        print(f"unit={unit} mode={mode:6s} d={d:4d}: per-query error = {100*out[:,0].mean():5.1f}%   pairwise swap prob = {100*out[:,1].mean():5.2f}%")
