"""T1c: certified Lambda_3(M,t) at large M + CERTIFIED upper bound for the kernel profile
 r(n) = |K^{(M)}_{3,n}|(2pi)^n/n! over the window.

Referee round 1 fix: the profile column previously used float(ball), which takes the midpoint
and discards the radius.  It now reports arb UPPER endpoints (.upper()), so the column is a
rigorous upper bound.  Kernel support is [M+1, 2M-2].
"""
import sys, time
from flint import arb, ctx
sys.path.insert(0, '/home/ethos/Math/operator_theory/scratch')
from entire2_t1 import krow_exact, lam_ball
from math import factorial

ctx.prec = 600
tp = arb.pi() * 2

def rball(lam, n):
    v = lam[n]
    return arb(abs(v).numerator) / arb(abs(v).denominator) * tp ** n / arb(factorial(n))

if __name__ == "__main__":
    print("  M    time   f_3(M,4)             f_3(M,2pi)           max_n r(n) <=   argmax n-M")
    for M in [40, 80, 160, 240, 320, 400, 500, 600]:
        t0 = time.time(); lam = krow_exact(3, M); tk = time.time() - t0
        f4 = lam_ball(lam, M, arb(4), 600) ** (arb(1) / M)
        fp = lam_ball(lam, M, tp, 600) ** (arb(1) / M)
        best, arg = arb(0), None
        for n in range(M + 1, 2 * M + 1):
            if not lam.get(n):
                continue
            r = rball(lam, n)
            if arg is None or r.upper() > best.upper():
                best, arg = r, n - M
        print(" %4d %6.1fs  %-20s %-20s %12.4f   %d"
              % (M, tk, f4.str(9, radius=True), fp.str(9, radius=True), float(best.upper()), arg))
        sys.stdout.flush()
    print("\ntail of the profile (referee fix 5): r(n) at n-M = 25")
    for M in [100, 201, 215]:
        lam = krow_exact(3, M)
        n = M + 25
        print("   M=%3d  r(M+25) <= %.3g   (also n-M=28: %.3g)"
              % (M, float(rball(lam, n).upper()), float(rball(lam, M + 28).upper())))
