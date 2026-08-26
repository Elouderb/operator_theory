import numpy as np
Nw = 1600            # degrees in w = z^2, so n up to 3200
J  = 220
A = np.zeros(Nw+1); A[0] = 0.5; A[1] = 0.5      # A_1 = (1+w)/2
c_e1 = np.zeros(Nw+1); c_e3 = np.zeros(Nw+1)
for j in range(1, J+1):
    w = 2.0**(-j)
    c_e1 += w*A
    A3 = np.convolve(np.convolve(A, A)[:Nw+1], A)[:Nw+1]
    c_e3 += w*A3
    A = 0.5*(np.convolve(A, A)[:Nw+1]); A[0] += 0.5
# c_{2m} for m>=0 ; odd parts: c_1 = 1 (e1), c_3 = 1 (e3)
print("e1: c0=%.10f c2=%.10f c4=%.10f c6=%.10f c8=%.10f" % tuple(c_e1[:5]))
print("published    0.5892836537  0.3429835769  0.0542483836  0.0085406970  0.0032694622")
print("sum c_n (e1) = %.12f  (should be 2 - 1 = 1 for even part)" % c_e1.sum())
np.save('/tmp/claude-1000/-home-ethos-Math-operator-theory/382cb101-464b-4a5e-9427-1b3716382cfc/scratchpad/c_e1.npy', c_e1)
np.save('/tmp/claude-1000/-home-ethos-Math-operator-theory/382cb101-464b-4a5e-9427-1b3716382cfc/scratchpad/c_e3.npy', c_e3)
# ratio lambda
ms = np.arange(500, 1001)
r = c_e1[ms]/c_e3[ms]
print("lambda = c_n(e1)/c_n(e3) at n=1000..2000: %.16f .. %.16f (spread %.2e)" % (r[0], r[-1], r.max()-r.min()))
print("claimed 0.09295565690643877031")

# ---- coefficient asymptotics fits (even n only; c array indexed by m, n=2m) ----
import math
n = 2*np.arange(1, Nw+1); y = np.log(c_e1[1:])
def fit(lo, hi, cols, fixB=None):
    m = (n >= lo) & (n <= hi); nn = n[m].astype(float); yy = y[m].copy()
    Xs = {'1': np.ones_like(nn), 's': np.sqrt(nn), 'l': np.log(nn), 'i': 1/np.sqrt(nn), 'j':1/nn}
    if fixB is not None: yy = yy - fixB*np.sqrt(nn)
    X = np.stack([Xs[c] for c in cols], 1)
    b, *_ = np.linalg.lstsq(X, yy, rcond=None)
    res = yy - X@b
    return b, np.sqrt((res**2).mean())
Btrue = -2*math.sqrt(2*math.log(2))
print("\n-2*sqrt(2 ln2) = %.8f" % Btrue)
for lo, hi in ((200,1400),(600,2000),(1000,2000),(1600,3200)):
    b, r = fit(lo, hi, ['1','s','l'])
    print("  [%4d,%4d] A=%8.4f B=%.6f C=%.4f rms=%.2e" % (lo,hi,b[0],b[1],b[2],r))
for lo, hi in ((200,1400),(1000,3200)):
    b, r = fit(lo, hi, ['1','s','l','i'])
    print("  4-param [%4d,%4d] A=%8.4f B=%.6f C=%.4f E=%.3f rms=%.2e" % (lo,hi,b[0],b[1],b[2],b[3],r))
for lo, hi in ((200,1400),(1000,3200)):
    b, r = fit(lo, hi, ['1','l','i'], fixB=Btrue)
    print("  B fixed [%4d,%4d] A=%8.4f C=%.4f E=%.3f rms=%.2e" % (lo,hi,b[0],b[1],b[2],r))

b5, r5 = fit(1000, 3200, ['1','s','l','i','j'])
print("  5-param [1000,3200] B=%.6f C=%.4f E=%.3f F=%.2f rms=%.2e" % (b5[1],b5[2],b5[3],b5[4],r5))
# ---- one-sided Taylor coefficients at z=1: g_k = sum_n C(n,k) c_n ----
from scipy.special import gammaln
cn = np.zeros(2*Nw+2); cn[2*np.arange(0,Nw+1)] = c_e1; cn[1] = 1.0
nz = np.nonzero(cn)[0].astype(float); v = np.log(cn[nz.astype(int)])
print("\n one-sided Taylor coefficients at z=1 (g_k = sum_n binom(n,k) c_n):")
gs = {}
for k in range(2, 46, 6):
    m = nz >= k
    lg = gammaln(nz[m]+1)-gammaln(k+1)-gammaln(nz[m]-k+1)+v[m]
    g = np.exp(lg - lg.max()).sum()*np.exp(lg.max())
    gs[k] = g
    print("   k=%2d  g_k=%.6e  g_k^(1/k)=%.4f   g_k/k! = %.3e" % (k, g, g**(1.0/k), np.exp(np.log(g)-gammaln(k+1))))
ks = np.array(sorted(gs)); vv = np.array([gs[k]**(1.0/k) for k in ks])
A_ = np.polyfit(ks[2:], vv[2:], 1); print("   slope of g_k^{1/k} vs k = %.4f   vs 1/(2 e ln2) = %.4f" % (A_[0], 1/(2*np.e*np.log(2))))
