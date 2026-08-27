#!/usr/bin/env python
"""Card e22b8247 (5): 2[r]2=4 on the third strip.  M_q(a,a)=a^2 iff a in {1,2}, every q."""
from mpmath import mp, mpf, lambertw, log, exp, e as E, re, nstr
mp.dps=30
def al(q): return (1-q)/q
def Phi(q,x): return (1-q)*x+q*log(x)
def PhiInv(q,s): A=al(q); return re(lambertw(A*exp(s/q))/A)
def M(q,a,b): return PhiInv(q,b*Phi(q,a))
def a_plus(q): A=al(q); return re(lambertw(A*exp(A+1/E))/A)
print("M_q(2,2)-4 and a_+(q) vs 2, over q:")
for qv in ['0.05','0.1','0.25','0.5','0.75','0.9','0.99','0.999']:
    q=mpf(qv)
    print("  q=%-7s M_q(2,2)-4=%-10s  a_+(q)=%-14s  a_+<2? %s   T_q(2,1)-2=%s"
          %(qv, nstr(M(q,2,2)-4,4), nstr(a_plus(q),12), a_plus(q)<2, nstr(M(q,2,1)-2,4)))
print()
print("Phi_q(a^2)-a Phi_q(a) = (1-q)a^2+2q ln a - (1-q)a^2 - q a ln a = q ln a (2-a):")
print("  => M_q(a,a)=a^2 iff a=1 or a=2, for every q in (0,1).  Check a=1.9,2,2.1 at q=0.5:")
for av in ['1.9','2','2.1']:
    a=mpf(av); print("    a=%-5s M_0.5(a,a)-a^2 = %s"%(av,nstr(M(mpf('0.5'),a,a)-a**2,6)))
print()
print("sup_q a_+(q) = a_+(1) = e^{1/e} = %s  <  2  =>  base 2 is in the Kneser regime for EVERY q."
      % nstr(mp.e**(1/mp.e),12))
