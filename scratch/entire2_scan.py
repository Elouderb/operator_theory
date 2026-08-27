"""Full scan of the descent-kernel profile  r^{(M)}(n) = |K^{(M)}_{3,n}| (2pi)^n / n!.

Rigorous: kernel exact over Q, profile bounded above by arb ball UPPER endpoints
(.upper()), never float(ball).  Prints one line per M so partial output is usable.
"""
import sys, time
from fractions import Fraction as Fr
from math import comb, factorial
from flint import arb, ctx
sys.path.insert(0, '/home/ethos/Math/operator_theory/scratch')
from entire2_t1 import krow_exact

ctx.prec = 200
TP = arb.pi() * 2

def profile_max(lam, M):
    """certified upper bound for max_n r(n), and its argmax offset n-M"""
    best, arg = arb(0), None
    for n in range(M + 1, 2 * M + 1):
        v = lam.get(n)
        if not v:
            continue
        r = arb(abs(v).numerator) / arb(abs(v).denominator) * TP ** n / arb(factorial(n))
        if arg is None or r.upper() > best.upper():
            best, arg = r, n - M
    return best, arg

if __name__ == "__main__":
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    step = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    run = arb(0)
    for M in range(lo, hi + 1, step):
        t0 = time.time()
        lam = krow_exact(3, M)
        b, a = profile_max(lam, M)
        if b.upper() > run.upper():
            run = b
        print("M=%4d  max_r<=%12.4f  at n-M=%2d   running_sup<=%.4f   [%.1fs]"
              % (M, float(b.upper()), a, float(run.upper()), time.time() - t0))
        sys.stdout.flush()
