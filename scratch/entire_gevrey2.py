import sys, math
sys.path.insert(0, '/home/ethos/Math/operator_theory/scratch')
from entire_system import solve_forward
N = 500
for lab, free in [("c3=1", {3: 1}), ("c5=1", {5: 1})]:
    c = solve_forward(N, free)
    lg = lambda f: math.log(abs(f).numerator) - math.log(abs(f).denominator)
    print("=== free %s :  s_n = sqrt(|c_{n+2}/c_n| / ((n+1)(n+2)))" % lab)
    for n in [100, 200, 300, 400, 498]:
        s = math.exp(0.5*(lg(c[n+2]) - lg(c[n]))) / math.sqrt((n+1)*(n+2))
        print("   n=%3d  s_n=%.7f   1/s_n=%.6f   (1/pi - s_n)*n = %.5f" %
              (n, s, 1/s, (1/math.pi - s)*n))
    print("   1/pi = %.7f,  pi = %.6f" % (1/math.pi, math.pi))
