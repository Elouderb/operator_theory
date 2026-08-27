"""Verification of the identities used in section 1 of
theorems/characterization_entire_round2.md  (Prop 1.1, Theorem J).

Referee round 1 fix: the previous version applied the factor (1+m/k) TWICE in R(n,rho)
(the a-recursion already produces A_m = |kappa_{n,m}| n!/(n-1+m)! exactly), which made the
reported n_0 too small.  Corrected below.
"""
from fractions import Fraction as Fr
from math import comb, factorial, exp

bad = 0
for n in range(3, 60):                     # exact identity of Prop 1.1, over Q
    k = n - 1
    for m in range(2, n):
        lhs = Fr((-1)**m * (n-1+m) * comb(n-1, m) * factorial(n),
                 (n-1) * n * factorial(n-1+m))
        pr = Fr(1)
        for i in range(m):
            pr *= Fr(k-i, k+1+i)
        if lhs != Fr((-1)**m, factorial(m)) * pr * Fr(k+m, k):
            bad += 1
print("Prop 1.1: kappa_{n,m} n!/(n-1+m)! = (-1)^m/m! (1+m/k) prod_{i<m}(k-i)/(k+1+i), k=n-1")
print("   exact violations for 2<=m<n<=59 :", bad)

def R(n, rho):
    """A_m = |kappa_{n,m}| n!/(n-1+m)! = C(k,m)(k-1)!/(k+m-1)!;  R_n = sum_{m=2}^{k} A_m rho^{m-1}."""
    k = n - 1
    if k < 2:
        return 0.0
    a = (k-1)/(2*(k+1))                    # A_2
    p = rho
    s = a * p
    for m in range(2, k):
        a *= (k-m)/((m+1)*(k+m))           # A_{m+1}/A_m
        p *= rho
        t = a * p
        s += t
        if t < 1e-300 and m > rho + 50:
            break
    return s

g = lambda r: (exp(r)-1-r)/r
print("\nTheorem J: R_n(rho) increases to g(rho); need R_n>=1 for n>=n0 when rho>tau*")
print("%-12s %-12s %s" % ("rho", "g(rho)", "R_n at n=5,10,20,50,100,200,400,1000"))
for rho in [1.2564312, 1.3, 2.0, 6.283185307]:
    vals = [R(n, rho) for n in [5, 10, 20, 50, 100, 200, 400, 1000]]
    mono = all(vals[i] < vals[i+1] for i in range(len(vals)-1))
    n0 = next((n for n in range(3, 20000) if R(n, rho) >= 1), None)
    print("%-12.7g %-12.6g %s  incr=%s  n0=%s"
          % (rho, g(rho), " ".join("%.5g" % v for v in vals), mono, n0))
