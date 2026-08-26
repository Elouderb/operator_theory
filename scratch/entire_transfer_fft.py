"""Independent discretisation of L_q by FFT collocation (no binomial formula).

Basis phi_k(u) = (u/R)^k.  (L_q phi_k)(u) = phi_k(w) + phi_k(-w), w = sqrt(u-1/4).
Sample on |u| = r = 0.95 R, take the discrete Fourier (Taylor) coefficients, and read
off the matrix in the same weighted basis.  Compare with the exact-binomial build of
scratch/entire_transfer.py; the point is that this build is NOT triangular by
construction, so spec = {2,0,...} is a real check rather than a tautology.
"""
import numpy as np
from math import sqrt

def mat_fft(N, R, ratio=0.95):
    r = ratio * R
    Np = 4 * N
    th = 2 * np.pi * np.arange(Np) / Np
    u = r * np.exp(1j * th)
    w = np.sqrt(u - 0.25)                       # one branch; the other is -w
    M = np.zeros((N, N), dtype=complex)
    for k in range(N):
        vals = (w / R) ** k + (-w / R) ** k     # (L phi_k)(u_j)
        coef = np.fft.fft(vals) / Np            # [u^l] * r^l
        M[:, k] = coef[:N] / r ** np.arange(N) * R ** np.arange(N)
    return M

if __name__ == "__main__":
    print("R_min=(1+sqrt2)/2=%.6f ;  FFT-collocation build (independent of the binomial build)"
          % ((1 + sqrt(2)) / 2))
    for R in [1.25, 2.0]:
        for N in [40, 80]:
            ev = np.linalg.eigvals(mat_fft(N, R))
            ev = ev[np.argsort(-np.abs(ev))]
            print("  R=%-4s N=%-3d  |lam|_max=%.6f  next=%.3g  min|lam-1|=%.6f"
                  % (R, N, abs(ev[0]), abs(ev[1]), np.min(np.abs(ev - 1.0))))
    # sanity: the binomial build is triangular for EVERY R, even where the theorem fails
    import importlib.util, sys
    spec = importlib.util.spec_from_file_location(
        "et", "/home/ethos/Math/operator_theory/scratch/entire_transfer.py")
    print("  (binomial build at R=1.15 < R_min, where the hypothesis fails:)")
    from math import comb
    def mat(N, R):
        A = np.zeros((N, N))
        for k in range(N):
            for i in range(k, (N - 1) // 2 + 1):
                A[k, 2 * i] = 2 * comb(i, k) * ((-0.25) ** (i - k)) * (R ** (k - 2 * i))
        return A
    ev = np.linalg.eigvals(mat(80, 1.15))
    print("     spectrum {%.4f, 0...}, min|lam-1| = %.4f  -- triangular by construction, vacuous"
          % (max(abs(ev)), np.min(np.abs(ev - 1.0))))
