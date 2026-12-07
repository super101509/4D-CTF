import numpy as np
rng = np.random.default_rng(3)
k = 5
def H_norm(i, j, dt):
    kv = np.zeros(k, dt); kv[i] = 1; kv[j] = -1
    kv = kv / np.sqrt((kv*kv).sum(dtype=dt)).astype(dt)    # L2-normalised key (DeltaNet/DeltaProduct style)
    return (np.eye(k, dtype=dt) - dt(2.0)*np.outer(kv, kv)).astype(dt)
def H_int(i, j, dt):
    kv = np.zeros(k, dt); kv[i] = 1; kv[j] = -1                # unnormalised integer key, beta = 1
    return (np.eye(k, dtype=dt) - np.outer(kv, kv)).astype(dt)
for dt in [np.float32, np.float16]:
    print("dtype", dt.__name__, " H_norm(0,1) =\n", H_norm(0,1,dt)[:2,:2])
    for name, Hf in [('normalised beta=2', H_norm), ('integer beta=1', H_int)]:
        S = np.eye(k, dtype=dt); P = np.eye(k, dtype=np.float64)
        checkpoints = {10**3, 10**4, 10**5, 10**6}
        for n in range(1, 10**6+1):
            i, j = rng.choice(k, 2, replace=False)
            S = (S @ Hf(i, j, dt)).astype(dt)
            Pm = np.eye(k); Pm[[i, j]] = Pm[[j, i]]
            P = P @ Pm
            if n in checkpoints:
                dev = np.abs(S.astype(np.float64) - P).max()
                dec_ok = np.array_equal(np.argmax(S.astype(np.float64), axis=0), np.argmax(P, axis=0))
                print(f"  {name:18s} N={n:>8d}: max|S-P| = {dev:.3e}, argmax decode correct = {dec_ok}")
