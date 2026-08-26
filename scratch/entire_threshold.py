import sys
sys.path.insert(0, '/home/ethos/Math/operator_theory/scratch')
from mpmath import mp, mpf, pi
from entire_descent import kernel, lam

mp.dps = 120
taus = [mpf(5), mpf('5.5'), mpf(6), 2*pi, mpf('6.6'), mpf(7)]
print("f_j(M,tau) = Lam_j(M,tau)^(1/M);  j=3")
print("   M " + "".join("  %-11.4f" % float(t) for t in taus))
KER = {}
for M in [60, 100, 140]:
    rows, W = kernel(M)
    KER[M] = (rows, W)
    print("  %3d" % M + "".join("  %-11.6g" % float(lam(rows, W, 3, t) ** (mpf(1)/M)) for t in taus))
print()
print("j-dependence at M=140:")
for tau in [mpf(1), mpf(4), 2*pi]:
    rows, W = KER[140]
    s = "  tau=%-8.4f " % float(tau)
    for j in [2, 3, 4, 5, 8, 12, 40, 100, 139]:
        L = lam(rows, W, j, tau)
        s += " j=%d:%.4g" % (j, float(L ** (mpf(1)/140)) if L > 0 else 0.0)
    print(s)
