"""Descent kernel:  c_{k+1} = [sum_{m=2}^k (-1)^m (k+m) C(k,m) c_{k+m}] / (k(k+1)).

Given the "window" values c_n, M+1 <= n <= 2M, every c_j with j <= M is a
linear functional of the window:  c_j = sum_n K[j][n] c_n.
If Phi is entire of exponential type <= tau then |c_n| <= C tau^n / n!, so
    |c_j| <= C * Lam_j(M,tau),   Lam_j = sum_n |K[j][n]| tau^n / n!.
If Lam_j(M,tau) -> 0 as M -> oo, every entire solution of type < tau has c_j = 0.
"""
import sys
from mpmath import mp, mpf, binomial, factorial, log, exp

def kernel(M, dps=120):
    mp.dps = dps
    W = list(range(M + 1, 2 * M + 1))            # window indices
    idx = {n: i for i, n in enumerate(W)}
    rows = {}
    for n in W:
        v = [mpf(0)] * M
        v[idx[n]] = mpf(1)
        rows[n] = v
    for k in range(M - 1, 0, -1):                # produces c_{k+1}, k+1 <= M
        acc = [mpf(0)] * M
        for m in range(2, k + 1):
            n = k + m
            if n not in rows:
                continue
            co = mpf((-1) ** m) * mpf(k + m) * binomial(k, m) / (mpf(k) * mpf(k + 1))
            r = rows[n]
            for i in range(M):
                if r[i] != 0:
                    acc[i] += co * r[i]
        rows[k + 1] = acc
    return rows, W

def lam(rows, W, j, tau):
    w = [mpf(tau) ** n / factorial(n) for n in W]
    r = rows[j]
    return sum(abs(r[i]) * w[i] for i in range(len(W)))

if __name__ == "__main__":
    taus = [mpf('1.0'), mpf('1.2564'), mpf('2'), mpf('4'), mpf('8')]
    print("Lam_3(M,tau)^(1/M)  (effective per-step factor; <1 => c_3=0 forced)")
    print("   M " + "".join("  tau=%-12s" % t for t in taus))
    for M in [20, 40, 60, 80, 100]:
        rows, W = kernel(M)
        out = "  %3d" % M
        for t in taus:
            L = lam(rows, W, 3, t)
            out += "  %-14.6g" % float(L ** (mpf(1) / M)) if L > 0 else "  0"
        print(out)
