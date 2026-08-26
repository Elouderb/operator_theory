import sys
sys.path.insert(0, '/home/ethos/Math/operator_theory/scratch')
from mpmath import mp, mpf, pi
from entire_descent import kernel, lam
for M in [300, 360]:
    rows, W = kernel(M, dps=300)
    out = "M=%d :" % M
    for t in [mpf(4), mpf(6), 2*pi, mpf('6.6')]:
        out += "  tau=%.4f:%.6g" % (float(t), float(lam(rows, W, 3, t) ** (mpf(1)/M)))
    print(out); sys.stdout.flush()
