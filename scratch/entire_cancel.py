"""Falsification test (referee §6.2b, reproduced): the leading constant A is a linear
functional of the free odd data, so it can be cancelled.  Killing the top p levels
pushes the nearest Borel singularity from pi to (2p+1)pi."""
import sys
sys.path.insert(0, '/home/ethos/Math/operator_theory/scratch')
from fractions import Fraction as F
from entire_system import solve_forward
from mpmath import mp, mpf, pi, log
mp.dps = 60
N = 220

def combo(xs, free_idx):
    cs = [solve_forward(N, {j: 1}) for j in free_idx]
    return [sum(x * c[n] for x, c in zip(xs, cs)) for n in range(N + 1)]

def solve_kill(p):
    """x_0=1 plus p unknowns, killing c_n at p large even indices."""
    free_idx = [3 + 2 * i for i in range(p + 1)]
    cs = [solve_forward(N, {j: 1}) for j in free_idx]
    tests = [200 - 2 * k for k in range(p)]
    A = [[cs[i + 1][t] for i in range(p)] for t in tests]
    b = [-cs[0][t] for t in tests]
    for i in range(p):                          # exact Gaussian elimination over Q
        piv = next(r for r in range(i, p) if A[r][i] != 0)
        A[i], A[piv] = A[piv], A[i]; b[i], b[piv] = b[piv], b[i]
        for r in range(i + 1, p):
            f = A[r][i] / A[i][i]
            for cix in range(i, p): A[r][cix] -= f * A[i][cix]
            b[r] -= f * b[i]
    x = [F(0)] * p
    for i in range(p - 1, -1, -1):
        x[i] = (b[i] - sum(A[i][j] * x[j] for j in range(i + 1, p))) / A[i][i]
    return free_idx, [F(1)] + x

print("levels killed | free data (c3,c5,...) | measured Borel radius / pi")
for p in range(0, 4):
    free_idx, xs = solve_kill(p)
    c = combo(xs, free_idx)
    def W(n):
        v = mpf(c[n].numerator) / mpf(c[n].denominator)
        return abs(v) * pi ** n * n / mp.factorial(n)
    n1, n2 = 60, 180
    r = (W(n1) / W(n2)) ** (mpf(1) / (n2 - n1))
    print("  p=%d | %s | %s" % (p,
          ", ".join("%.4f" % float(v) for v in xs), mp.nstr(r, 6)))
