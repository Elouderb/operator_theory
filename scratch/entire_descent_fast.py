"""Descent kernel by DUAL substitution -- O(M^2) instead of O(M^3).

Row K^{(M)}_{j,.} of Lemma 6.1 is obtained by starting from the functional
lambda = e_j and repeatedly eliminating its lowest index using (3.1) with k=n-1:
    c_n = sum_{m=2}^{n-1} (-1)^m (n-1+m) C(n-1,m) c_{n-1+m} / ((n-1)n),
whose indices n+1..2n-2 are all higher.  After eliminating n=j..M the functional
is supported on the window [M+1,2M] and equals K^{(M)}_{j,.}.
Independent of scratch/entire_descent.py (which propagates the M window rows forward).
"""
from mpmath import mp, mpf, binomial, factorial

def krow(j, M, dps=200):
    mp.dps = dps
    lam = {j: mpf(1)}
    for n in range(j, M + 1):
        a = lam.pop(n, None)
        if a is None or a == 0:
            continue
        den = mpf((n - 1) * n)
        for m in range(2, n):
            co = mpf((-1) ** m) * mpf(n - 1 + m) * binomial(n - 1, m) / den
            lam[n - 1 + m] = lam.get(n - 1 + m, mpf(0)) + a * co
    return lam

def Lam(lam, M, tau):
    return sum(abs(v) * mpf(tau) ** n / factorial(n)
               for n, v in lam.items() if M + 1 <= n <= 2 * M)

if __name__ == "__main__":
    import sys
    from mpmath import pi
    # cross-validation against scratch/entire_descent.py
    for M, dps in [(100, 200), (100, 400), (360, 300), (360, 500)]:
        lam = krow(3, M, dps)
        v = float(Lam(lam, M, 2 * pi) ** (mpf(1) / M))
        print("check  M=%3d dps=%3d  f_3(2pi) = %.9g   (old impl: 1.08785705783 / 1.019999)"
              % (M, dps, v))
        sys.stdout.flush()
