"""Unweighted transfer operator of q(w)=w^2+1/4 on Taylor coefficients.

(L f)(u) = f(w)+f(-w),  w^2 = u-1/4   =>   (L f)(u) = 2 sum_i f_{2i} (u-1/4)^i.
Weighted basis f~_k = f_k R^k  (H^2 of D(0,R) up to normalisation):
   M[k, 2i] = 2 C(i,k) (-1/4)^{i-k} R^{k-2i},  i >= k.
Compact for R > (1+sqrt2)/2 = 1.20711 (inverse branches map D(0,R) into D(0,sqrt(R+1/4))).
"""
import numpy as np
from math import comb, sqrt

def mat(N, R):
    M = np.zeros((N, N))
    for k in range(N):
        for i in range(k, (N - 1) // 2 + 1):
            M[k, 2 * i] = 2 * comb(i, k) * ((-0.25) ** (i - k)) * (R ** (k - 2 * i))
    return M

print("R_min = (1+sqrt2)/2 = %.6f" % ((1 + sqrt(2)) / 2))
for R in [1.25, 1.3, 1.5, 2.0, 3.0]:
    for N in [80, 160]:
        ev = np.linalg.eigvals(mat(N, R))
        ev = ev[np.argsort(-np.abs(ev))]
        top = ", ".join("%.6f%+.6fi" % (z.real, z.imag) for z in ev[:5])
        d1 = np.min(np.abs(ev - 1.0))
        print("R=%-4s N=%-4d  |lam| top: %s   min|lam-1|=%.3g" % (R, N, top, d1))
