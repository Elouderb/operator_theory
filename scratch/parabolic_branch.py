#!/usr/bin/env python
"""Card e22b8247 (1, cont.): where f_{q,a} fails to be holomorphic, relative to L and to R.

f_{q,a}(y) = (1/al) W(al e^{cy}), c = Phi_q(a)/q.  Principal W is singular exactly on
(-inf,-1/e]; al e^{cy} lands there iff  Im(cy) = pi(2k+1)  and  Re(cy) >= -1-ln al.
So in the y-plane the singular set is the family of HORIZONTAL HALF-LINES
    R_k = { y : Im y = pi(2k+1)/c ,  Re y >= (-1-ln al)/c },  k in Z,
the images of the critical value w_k = q(-1-ln al) + i q pi(2k+1) of Phi_q under w -> w/Phi_q(a).
q=1: al->0 so the half-lines start at Re y = +inf: f = a^y is entire.  Otherwise f is
single-valued holomorphic on C minus these cuts; the strip |Im y| < pi/c is cut-free.
"""
from mpmath import mp, mpf, mpc, lambertw, log, exp, pi, e as E, re, im, arg

mp.dps = 25
def al(q):     return (1-q)/q
def Phi(q,x):  return (1-q)*x + q*log(x)
def C(q,a):    return al(q)*(a-1)+log(a) if q<1 else log(a)
def a_plus(q):
    if q==1: return mp.e**(1/mp.e)
    A=al(q); return re(lambertw(A*exp(A+1/E))/A)
def Lfix(q,a,k=0): return exp(-lambertw(-C(q,a),k))

print("=== (1c) branch geometry of f_{q,a} (cuts of Phi_q^{-1}=W-form) ===")
print("%-4s %-9s %-9s %-11s %-11s %-24s %-8s %-8s %-8s" %
      ("q","a","c","Im cut","cut Re>=","L","|Im L|","d(L,cut)","Re L"))
for q in [mpf('0.5'), mpf(1)]:
    ap = a_plus(q)
    for a in [ap+mpf('0.01'), mpf('1.5'), mpf(2), mp.e]:
        L = Lfix(q,a)
        if q==1:
            print("%-4s %-9s %-9s %-11s %-11s %-24s %-8s %-8s %-8s" %
                  (mp.nstr(q,3),mp.nstr(a,6),mp.nstr(log(a),6),"none (entire)","-",
                   mp.nstr(L,8),mp.nstr(abs(im(L)),5),"inf",mp.nstr(re(L),5)))
            continue
        A=al(q); c = Phi(q,a)/q
        ycut = pi/c; x0 = (-1-log(A))/c
        # distance from L to the union of the two nearest half-lines
        d = ycut - abs(im(L)) if re(L) >= x0 else abs(mpc(re(L)-x0, ycut-abs(im(L))))
        print("%-4s %-9s %-9s %-11s %-11s %-24s %-8s %-8s %-8s" %
              (mp.nstr(q,3),mp.nstr(a,6),mp.nstr(c,6),"+-"+mp.nstr(ycut,5),mp.nstr(x0,5),
               mp.nstr(L,8),mp.nstr(abs(im(L)),5),mp.nstr(d,4),mp.nstr(re(L),5)))
print()
print("Check: is L strictly inside the cut-free strip |Im y| < pi/c, i.e. same component as R?")
for q in [mpf('0.5')]:
    for a in [a_plus(q)+mpf('0.01'), mpf('1.5'), mpf(2), mp.e, mpf(10), mpf(100)]:
        L=Lfix(q,a); c=Phi(q,a)/q
        print("  q=0.5 a=%-8s |Im L|=%-9s pi/c=%-9s  inside=%s   |lam|=%s"
              % (mp.nstr(a,6), mp.nstr(abs(im(L)),6), mp.nstr(pi/c,6), abs(im(L))<pi/c,
                 mp.nstr(abs(L*(q*C(q,a)+1-q)/((1-q)*L+q)),6)))
print()
print("Critical point/value of Phi_q (source of the cut):  x_c=-1/al,  Phi_q(x_c)=q(-1-ln al) +- i pi q")
for q in [mpf('0.25'),mpf('0.5'),mpf('0.75'),mpf('0.9'),mpf('0.99')]:
    A=al(q); print("  q=%-5s x_c=%-10s Re w_0=%-10s Im w_0=%-9s" %
        (mp.nstr(q,3),mp.nstr(-1/A,6),mp.nstr(q*(-1-log(A)),6),mp.nstr(q*pi,6)))
