import sys
sys.path.insert(0, '/home/ethos/Math/operator_theory/scratch')
from mpmath import mp, mpf, pi
from entire_descent import kernel, lam
# precision control: compare dps 120 vs 260 at M=100
for dps in (120, 260):
    rows, W = kernel(100, dps=dps)
    print("dps=%d M=100  Lam_3(tau=2pi)^(1/100) = %.12g" % (dps, float(lam(rows, W, 3, 2*pi) ** (mpf(1)/100))))
    sys.stdout.flush()
mp.dps = 260
for M in [180, 240]:
    rows, W = kernel(M, dps=260)
    out = "M=%d :" % M
    for t in [mpf(1), mpf(4), mpf(6), 2*pi, mpf('6.6'), mpf(7)]:
        out += "  tau=%.4f:%.6g" % (float(t), float(lam(rows, W, 3, t) ** (mpf(1)/M)))
    print(out); sys.stdout.flush()
