"""Gevrey constant of the generic formal solution:  |c_n| ~ C n! s^n n^b ?"""
import sys, math
sys.path.insert(0, '/home/ethos/Math/operator_theory/scratch')
from entire_system import solve_forward

N = 400
c = solve_forward(N, {3: 1})
def lg(fr):
    return math.log(abs(fr).numerator) - math.log(abs(fr).denominator)
print(" n    r_n=|c_{n+1}/c_n|/(n+1)   Richardson(2r_{2n}-r_n)")
prev = {}
for n in [24, 50, 100, 150, 200, 300, 398]:
    r = math.exp(lg(c[n+2]) - lg(c[n])) / 2 / (n + 1.5)
    prev[n] = r
    extra = ""
    if (n // 4) * 2 in prev:
        extra = "   %.8f" % (2 * r - prev[(n // 4) * 2])
    print("%4d   %.8f%s" % (n, r, extra))
s = prev[398]
print("s ~ %.6f   1/s ~ %.6f   2/s ~ %.6f   (pi=%.6f, 2pi=%.6f)" % (s, 1/s, 2/s, math.pi, 2*math.pi))
# sub-power correction: |c_n|/(n! s^n) ~ n^b ?
import math as m
for n in [50, 100, 200, 398]:
    v = lg(c[n]) - m.lgamma(n+1) - n*m.log(s)
    print("  n=%d  log(|c_n|/(n! s^n)) = %.4f   /log n = %.4f" % (n, v, v/m.log(n)))
