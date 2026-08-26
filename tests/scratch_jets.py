import mpmath as mp, math
mp.mp.dps = 50
K = 100; J = 170
def sq(a):
    n = len(a); out = [mp.mpf(0)]*n
    for i in range(n):
        ai = a[i]
        if ai == 0: continue
        for j in range(0, n-i):
            out[i+j] += ai*a[j]
    return out
def jet_D(z0):
    S = [mp.mpf(0)]*K; S[0] = z0; S[1] = mp.mpf(1)
    D = list(S)                      # P(z) = z term
    w = mp.mpf(1)
    for j in range(1, J+1):
        S = sq(S); S = [x/2 for x in S]; S[0] += mp.mpf(1)/2
        w /= 2
        for i in range(K): D[i] += w*S[i]
    return D
def radius(d, lo, hi):
    import numpy as np
    ks = np.arange(lo, hi+1, dtype=float)
    y = np.array([float(mp.log(abs(d[int(k)]))) for k in ks])
    X = np.stack([np.ones_like(ks), ks, np.sqrt(ks), np.log(ks)], 1)
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    return math.exp(-b[1])
for delta in ('0.2','0.1','0.05','0.02'):
    d = jet_D(mp.mpf(-1)+mp.mpf(delta))
    R = radius(d, 46, K-1)
    print("delta=%-6s R=%.7f  R/delta=%.4f" % (delta, R, R/float(delta)))
d0 = jet_D(mp.mpf(0)); print("calibration at z0=0: R=%.6f (true 1)" % radius(d0, 46, K-1))
