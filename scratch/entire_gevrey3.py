"""Corrected Gevrey normalisation:  |c_n| ~ A n! pi^{-n} / n,  A linear in the free data."""
import sys, math
sys.path.insert(0, '/home/ethos/Math/operator_theory/scratch')
from fractions import Fraction as F
from entire_system import solve_forward
from mpmath import mp, mpf, pi, log, exp
mp.dps = 40

def W(c, n):                       # signed  c_n * pi^n * n / n!
    v = mpf(c[n].numerator) / mpf(c[n].denominator)
    return v * pi ** n * n / mp.factorial(n)

N = 210
cases = [("c3=1", {3: 1}), ("c5=1", {5: 1}), ("c7=1", {7: 1}), ("c3=1,c5=-1", {3: 1, 5: -1})]
print("signed  c_n * pi^n * n / n!   at n = 60,100,140,200")
for lab, free in cases:
    c = solve_forward(N, free)
    print("  %-12s " % lab + "  ".join(mp.nstr(W(c, n), 12) for n in [60, 100, 140, 200]))
c3 = solve_forward(N, {3: 1}); c5 = solve_forward(N, {5: 1})
print("  additivity check: A(c3=1) - A(c5=1) = %s" % mp.nstr(W(c3,200) - W(c5,200), 12))
print()
print("sign pattern of c_n (n even, n=60..80): " +
      "".join("+" if c3[n] > 0 else "-" for n in range(60, 82, 2)) + "   (period 4 in n)")
print("=> leading Borel singularities at +- i*pi, not on the real axis")
print()
print("|c_n|^(1/n)/n  ->  1/(e*pi) = %s" % mp.nstr(1/(mp.e*pi), 10))
for n in [100, 200]:
    a = abs(c3[n]); l = mpf(math.log(a.numerator) - math.log(a.denominator))
    print("   n=%3d : %s" % (n, mp.nstr(exp(l/n)/n, 8)))
