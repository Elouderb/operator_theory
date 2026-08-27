#!/usr/bin/env python
"""Card e22b8247 (3): the parabolic boundary a=a_+(q).  Closed-form jet at L=e, the formal
invariant beta, the Fatou coordinate, and T_{a_+}(h).

Exact inverse jet [PROVED]:  f^{-1}(e+u) = Phi_q(e+u)/Phi_q(a_+)
  = e + u + (1/c) sum_{n>=2} (-1)^{n-1} u^n/(n e^n),      c = Phi_q(a_+)/q = 1/e + al.
Hence  f(e+z) = e + z + a2 z^2 + a3 z^3 + ...,  a2 = 1/(2 c e^2) > 0,
       a3 = 2 a2^2 - A3 = 1/(2 c^2 e^4) - 1/(3 c e^3),
       beta := 1 - a3/a2^2 = -1 + (4/3) c e = 1/3 + (4/3) al e     (q=1: beta = 1/3).
Fatou coordinate on the attracting petal (z<0): Theta(z) = -1/(a2 z) - beta ln(-z) + gamma z + O(z^2),
Theta o f = Theta + 1;  gamma fitted numerically.
"""
from mpmath import mp, mpf, lambertw, log, exp, pi, e as E, re, taylor, findroot

mp.dps = 30
def al(q):     return (1-q)/q
def Phi(q,x):  return (1-q)*x + q*log(x)
def a_plus(q):
    A=al(q); return re(lambertw(A*exp(A+1/E))/A)
def mkf(q,a):
    A=al(q); c=Phi(q,a)/q
    return (lambda y: re(lambertw(A*exp(c*y))/A)), (lambda z: Phi(q,z)/Phi(q,a)), c

print("=== (3a) parabolic jet at L=e, a=a_+(q): closed form vs Taylor of the actual map ===")
print("%-6s %-14s %-14s %-16s %-16s %-14s" % ("q","a_+(q)","c=1/e+al","a2 (closed)","a3 (closed)","beta"))
data={}
for qv in ['0.25','0.5','0.75','0.9','1']:
    q=mpf(qv)
    if q==1:
        ap=mp.e**(1/mp.e); c=1/mp.e; A=mpf(0)
        f=lambda y: ap**y
    else:
        ap=a_plus(q); A=al(q); c=Phi(q,ap)/q
        f,finv,_=mkf(q,ap)
    a2=1/(2*c*mp.e**2); a3=1/(2*c**2*mp.e**4)-1/(3*c*mp.e**3)
    beta=1-a3/a2**2
    ts=taylor(lambda z: f(mp.e+z)-mp.e, 0, 3)
    print("%-6s %-14s %-14s %-16s %-16s %-14s  |dlam|=%.1e |da2|=%.1e |da3|=%.1e"
          % (qv, mp.nstr(ap,9), mp.nstr(c,9), mp.nstr(a2,9), mp.nstr(a3,9), mp.nstr(beta,9),
             float(abs(ts[1]-1)), float(abs(ts[2]-a2)), float(abs(ts[3]-a3))))
    data[qv]=(ap,c,a2,a3,beta)
print()
print("  beta = 1/3 + (4/3) al e   ->  q=1: 1/3 (classical, exp base e^{1/e});")
print("  al=(1-q)/q so beta blows up as q->0: beta(0.25)= %s, beta(0.1)= %s"
      % (mp.nstr(mpf(1)/3+mpf(4)/3*al(mpf('0.25'))*mp.e,8), mp.nstr(mpf(1)/3+mpf(4)/3*al(mpf('0.1'))*mp.e,8)))
print("  a2>0  =>  attracting petal is z<0 (y<e), repelling petal z>0 (y>e); 1<e is in the")
print("  attracting petal's basin (Delta concave with a double root at e => f(y)>y for y!=e).")
