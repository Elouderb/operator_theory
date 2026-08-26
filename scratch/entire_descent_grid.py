import sys
sys.path.insert(0, '/home/ethos/Math/operator_theory/scratch')
from mpmath import mp, mpf, pi
from entire_descent_fast import krow, Lam
TAUS = [mpf(4), mpf(6), 2 * pi, mpf('6.6'), mpf(7)]
print("f_3(M,tau) = Lam_3(M,tau)^(1/M),  dual-substitution kernel, dps=400")
print("   M   " + "".join("%-12.4f" % float(t) for t in TAUS))
res = {}
for M in [100, 140, 180, 240, 300, 340, 360, 380, 400, 420, 440, 460, 480, 500, 600]:
    lam = krow(3, M, 400)
    row = [float(Lam(lam, M, t) ** (mpf(1) / M)) for t in TAUS]
    res[M] = row
    print("  %4d " % M + "".join("%-12.6f" % v for v in row)); sys.stdout.flush()
print()
print("1/M extrapolations f(M2) + (f(M2)-f(M1))*M2/(M1-M2)  [i.e. linear in 1/M]:")
for (M1, M2) in [(300, 360), (300, 400), (400, 500), (500, 600)]:  # f_inf = f2 + (f1-f2)*M1/(M1-M2)
    ex = [res[M2][i] + (res[M1][i] - res[M2][i]) * M1 / (M1 - M2) for i in range(len(TAUS))]
    print("  (%d,%d) " % (M1, M2) + "".join("%-12.4f" % v for v in ex))
print("  tau/2pi " + "".join("%-12.5f" % float(t / (2 * pi)) for t in TAUS))
print()
print("j-dependence of f_j(140, 2pi):")
print("  " + "  ".join("j=%d:%.4f" % (j, float(Lam(krow(j, 140, 400), 140, 2*pi) ** (mpf(1)/140)))
                       for j in [3, 4, 5, 8, 12]))
