"""Entire solutions of (F1): the triangular Taylor system, verification + growth.

(F1): Phi(a)+Phi(b)=Phi(ab) whenever a+b=ab.  Roots of z^2-xz+x are a,b.
p_n(x)=a^n+b^n: p_0=2, p_1=x, p_n = x(p_{n-1}-p_{n-2}).
Phi=sum c_n x^n  =>  sum_n c_n (p_n - x^n) = 0.
Claim: [x^k] gives  c_0=0 (k=0) and, for k>=1,
   E_k:  sum_{m=1}^{k} (-1)^m (k+m) C(k,m) c_{k+m} = 0.
"""
from fractions import Fraction as F
from math import comb
import sympy as sp

x = sp.symbols('x')

def pn_list(N):
    p = [sp.Integer(2), x]
    for n in range(2, N + 1):
        p.append(sp.expand(x * (p[n - 1] - p[n - 2])))
    return p

def verify(N=14):
    p = pn_list(2 * N)
    # symbolic check of E_k for k=0..N
    ok = True
    for k in range(0, N + 1):
        cs = sp.symbols('c0:%d' % (2 * N + 1))
        expr = sum(cs[n] * (p[n] - x**n) for n in range(0, 2 * N + 1))
        coef = sp.expand(expr).coeff(x, k)
        if k == 0:
            pred = cs[0]
        else:
            pred = sum((-1)**m * (k + m) * comb(k, m) * cs[k + m] for m in range(1, k + 1))
            pred = sp.Rational(1, k) * pred
        if sp.simplify(coef - pred) != 0:
            ok = False
            print("MISMATCH k=", k, sp.simplify(coef - pred))
    print("E_k formula verified for k=0..%d:" % N, ok)
    # also: leading/lowest structure
    for n in [2, 3, 4, 5, 6, 7]:
        q = sp.Poly(sp.expand(p[n] - x**n), x)
        print("  n=%d deg(q_n)=%d ord(q_n)=%d lead=%s" %
              (n, q.degree(), min(m[0] for m in q.monoms() if q.coeff_monomial(x**m[0]) != 0),
               q.coeff_monomial(x**(n - 1))))
    return ok

def solve_forward(N, free):
    """free: dict n->Fraction for odd n (n=1,3,5,...). Returns c[0..N]."""
    c = [F(0)] * (N + 1)
    for n, v in free.items():
        if n <= N:
            c[n] = F(v)
    k = 1
    while 2 * k <= N:
        s = F(0)
        for m in range(1, k):
            s += F((-1)**m * (k + m) * comb(k, m)) * c[k + m]
        c[2 * k] = -s / F((-1)**k * 2 * k)
        k += 1
    return c

def residuals(c, N):
    """max |E_k| for all k with 2k<=N (should be 0)."""
    worst = F(0)
    for k in range(1, N // 2 + 1):
        s = sum(F((-1)**m * (k + m) * comb(k, m)) * c[k + m] for m in range(1, k + 1))
        if abs(s) > worst:
            worst = abs(s)
    return worst

if __name__ == "__main__":
    verify(12)
