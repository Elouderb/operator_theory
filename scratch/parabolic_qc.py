#!/usr/bin/env python
"""Card e22b8247 (1.4, referee round 1): the sheet obstruction.
r(q,a) = |Im L| c / pi = |arg L|/pi * (1 + al/C).   PROVED: r<1 <=> f_0(L)=L (principal branch).
Computes q_*(a) (r=1 in q), the critical q_c (joint r=1, d r/d a = 0), the q->0 limit r->a/(a-1),
the branch index k(r) = -floor((r+1)/2), and the two unconditional facts:
  (i)  g_0(z)=Phi_q(z)/Phi_q(a) (principal Log) fixes L_0 for EVERY (q,a);
  (ii) when r>1 no L_k, |k|<=4, is fixed by the principal-branch f_0.
"""
import numpy as np
from mpmath import mp, mpf, lambertw, log, exp, pi, e as E, re, im, findroot, nstr, arg

mp.dps = 40
def al(q):   return (1-q)/q
def Phi(q,x):return (1-q)*x+q*log(x)
def C(q,a):  return al(q)*(a-1)+log(a)
def ap(q):   A=al(q); return re(lambertw(A*exp(A+1/E))/A)
def Lk(q,a,k=0): return exp(-lambertw(-C(q,a),k))
def f0(q,a,y,k=0):
    A=al(q); c=Phi(q,a)/q; return lambertw(A*exp(c*y),k)/A
def g0(q,a,z):  return Phi(q,z)/Phi(q,a)
def r(q,a):
    L=Lk(q,a); c=Phi(q,a)/q; return abs(im(L))*c/pi

print("=== q_*(a): r(q,a)=1 ; below it the principal branch loses the fixed point ===")
for av in ['1.5','2','2.718281828459045','3','5','6','10','100']:
    a=mpf(av)
    lo, hi = mpf('1e-12'), mpf('0.9')          # bisection: r decreases through 1 in q
    for _ in range(200):
        mid=(lo+hi)/2
        if r(mid,a)>1: lo=mid
        else: hi=mid
    q=(lo+hi)/2
    print("  a=%-20s q_*=%-16s   lim_{q->0} r = a/(a-1) = %s"
          % (nstr(a,8), nstr(q,8), nstr(a/(a-1),8)))
print("  (r -> a/(a-1) > 1 as q->0 for EVERY a>1, so q_*(a)>0 always; q_*(a) ~ const/a.)")
for av,qv in [('6','1e-6'),('6','1e-10'),('100','1e-6'),('100','1e-10')]:
    print("    r(%s, a=%s) = %s" % (qv, av, nstr(r(mpf(qv),mpf(av)),7)))
print()
print("=== critical q_c: solve r=1 and dr/da=0 jointly ===")
def dr_da(q,a,h=mpf('1e-12')): return (r(q,a+h)-r(q,a-h))/(2*h)
sol=findroot(lambda q,a: (r(q,a)-1, dr_da(q,a)), (mpf('0.434'), mpf('1.352')))
qc, aarg = sol[0], sol[1]
print("  q_c = %s   a_argmax = %s   r = %s" % (nstr(qc,12), nstr(aarg,9), nstr(r(qc,aarg),12)))
print("  at the old value q=0.43401368 the interior max is r = %s"
      % nstr(max(r(mpf('0.43401368'), mpf(float(t))) for t in np.linspace(1.30,1.41,4001)),9))
print()
print("=== sup_a r = 1 for EVERY q (the GO region pinches as a->infty) ===")
for qv in ['0.5','0.9']:
    q=mpf(qv)
    print("  q=%-5s r(1e10)=%s r(1e100)=%s r(1e1000)=%s"
          % (qv, nstr(r(q,mpf('1e10')),7), nstr(r(q,mpf('1e100')),7), nstr(r(q,mpf('1e1000')),8)))
print()
print("=== branch index of the W-branch that fixes L, vs r:  k = -floor((r+1)/2) ===")
for (qv,av) in [('0.05','1.2'),('0.1','1.5'),('0.1','2'),('0.2','2'),('0.3','2'),('0.5','2')]:
    q=mpf(qv); a=mpf(av); L=Lk(q,a); rr=r(q,a)
    ks=[(k,abs(f0(q,a,L,k)-L)) for k in range(-4,3)]
    best=min(ks,key=lambda t:t[1])
    print("  q=%-5s a=%-5s r=%-8s best k=%-3d res=%.1e   predicted k=%d"
          % (qv,av,nstr(rr,5),best[0],float(best[1]),-int((float(rr)+1)//2)))
print()
print("=== g_0(z)=Phi_q(z)/Phi_q(a) fixes L_0 for EVERY (q,a); f_0 has NO fixed L_k when r>1 ===")
for (qv,av) in [('0.05','1.2'),('0.1','1.5'),('0.1','2'),('0.2','2'),('0.3','2'),('0.5','2'),
                ('0.5','1e6'),('0.9','10')]:
    q=mpf(qv); a=mpf(av); L=Lk(q,a); rr=r(q,a)
    resg=abs(g0(q,a,L)-L)
    resf=min(abs(f0(q,a,Lk(q,a,k))-Lk(q,a,k)) for k in range(-4,5))
    print("  q=%-5s a=%-7s r=%-8s |g_0(L_0)-L_0|=%.1e   min_k |f_0(L_k)-L_k|=%.1e"
          % (qv,av,nstr(rr,5),float(resg),float(resf)))
