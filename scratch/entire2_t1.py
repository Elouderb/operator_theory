"""T1: CERTIFIED descent-kernel numbers (card 74dd10b4).

Kernel rows K^{(M)}_{j,.} of Lemma 6.1 are computed in EXACT rational arithmetic
(fractions.Fraction) -- no floating point at all.  Only the final weighted sum
Lambda_j(M,t) = sum |K_{j,n}| t^n/n!  uses arb ball arithmetic (python-flint),
so the printed enclosure is a rigorous enclosure of an exactly-defined rational
functional.  Cross-checked against scratch/entire_descent_fast.py (mpmath).
"""
import sys, time
from fractions import Fraction as Fr
from math import comb, factorial

def krow_exact(j, M):
    """lam = K^{(M)}_{j,.} as exact rationals, supported on [M+1, 2M]."""
    lam = {j: Fr(1)}
    for n in range(j, M + 1):
        a = lam.pop(n, None)
        if not a:
            continue
        den = (n - 1) * n
        for m in range(2, n):
            co = Fr((-1) ** m * (n - 1 + m) * comb(n - 1, m), den)
            lam[n - 1 + m] = lam.get(n - 1 + m, Fr(0)) + a * co
    return lam

def lam_ball(lam, M, t, prec=400):
    """Rigorous enclosure of sum_{n=M+1}^{2M} |lam_n| t^n / n!  (t an arb ball)."""
    from flint import arb, ctx
    ctx.prec = prec
    s = arb(0)
    for n in range(M + 1, 2 * M + 1):
        v = lam.get(n)
        if not v:
            continue
        c = arb(abs(v).numerator) / arb(abs(v).denominator)
        s += c * t ** n / arb(factorial(n))
    return s

if __name__ == "__main__":
    from flint import arb, ctx
    ctx.prec = 400
    two_pi = arb.pi() * 2
    print("== certified Lambda_j(M,t)^(1/M)  (exact rational kernel + arb) ==")
    for M in [40, 60, 80, 100, 140]:
        t0 = time.time()
        lam = krow_exact(3, M)
        row = "  M=%3d" % M
        for name, t in [("4", arb(4)), ("6", arb(6)), ("2pi", two_pi), ("7", arb(7))]:
            L = lam_ball(lam, M, t)
            f = L ** (arb(1) / M)
            row += "  %s:%s" % (name, f.str(8, radius=True))
        print(row + "   [%.1fs]" % (time.time() - t0))
        sys.stdout.flush()
