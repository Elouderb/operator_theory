"""Growth of the formal solutions: free odd coefficients -> determined even ones."""
import sys, math
sys.path.insert(0, '/home/ethos/Math/operator_theory/scratch')
from fractions import Fraction as F
from entire_system import solve_forward, residuals

N = 160
for label, free in [("c3=1 only", {3: 1}),
                    ("c5=1 only", {5: 1}),
                    ("c3=1,c5=-1", {3: 1, 5: -1})]:
    c = solve_forward(N, free)
    r = residuals(c, N)
    print("=== %s   residual=%s" % (label, r))
    print("  n : |c_n|^(1/n)        (n!|c_n|)^(1/n)")
    for n in [10, 20, 40, 60, 80, 100, 120, 140, 160]:
        if c[n] == 0:
            print("   %3d : 0" % n); continue
        a = abs(c[n])
        l = math.log(a.numerator) - math.log(a.denominator)
        r1 = math.exp(l / n)
        r2 = math.exp((l + math.lgamma(n + 1)) / n)
        print("   %3d : %-18.6g %-18.6g" % (n, r1, r2))
