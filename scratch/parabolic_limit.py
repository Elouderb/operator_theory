#!/usr/bin/env python
"""Card e22b8247 (3, Q2 of third_strip.md S10): does T_q(a,h) converge as a -> a_+(q)^- at fixed h,
and is the limit the parabolic (Fatou) tetration T_{a_+}(h)?

Attracting regime, exact-inverse regular iteration:
    T_q(a,h) = lim_n f^{-n}( L + lam^h (f^n(1) - L) )      [error O(lam^n)]
Parabolic a=a_+:  Theta o f = Theta + 1 with Theta(z) = -1/(a2 z) + beta ln(-z) + gamma z   [ = w - beta ln w, w=-1/(a2 z) ],
    T_{a_+}(h) = f^{-n}( e + Theta^{-1}(Theta(z_n)+h) ),  z_n = f^n(1)-e   [error O(z_n^2), Richardson]
"""
import sys
from mpmath import mp, mpf, lambertw, log, exp, e as E, re, findroot, nstr

mp.dps = 30
def al(q):     return (1-q)/q
def Phi(q,x):  return (1-q)*x+q*log(x)
def C(q,a):    return al(q)*(a-1)+log(a)
def a_plus(q): A=al(q); return re(lambertw(A*exp(A+1/E))/A)
def Lfix(q,a): return re(exp(-lambertw(-C(q,a))))
def lam_of(q,a,L): return L*(q*C(q,a)+1-q)/((1-q)*L+q)

def maps(q,a):
    A=al(q); c=Phi(q,a)/q; Pa=Phi(q,a)
    return (lambda y: re(lambertw(A*exp(c*y))/A)), (lambda z: Phi(q,z)/Pa)

def T_attracting(q,a,h,n):
    f,finv=maps(q,a); L=Lfix(q,a); lm=lam_of(q,a,L)
    y=mpf(1)
    for _ in range(n): y=f(y)
    z=L+lm**h*(y-L)
    for _ in range(n): z=finv(z)
    return z,lm

def T_parabolic(q,h,n,ap=None):
    if ap is None: ap=a_plus(q)
    f,finv=maps(q,ap); c=Phi(q,ap)/q
    a2=1/(2*c*mp.e**2); a3=1/(2*c**2*mp.e**4)-1/(3*c*mp.e**3); beta=1-a3/a2**2
    # fit gamma so that Theta(f(z))-Theta(z)=1 exactly at a small test z
    def Th(z,g): return -1/(a2*z)+beta*log(-z)+g*z
    z0=mpf('-1e-4')
    g=findroot(lambda g: Th(f(mp.e+z0)-mp.e,g)-Th(z0,g)-1, mpf(0))
    y=mpf(1)
    for _ in range(n): y=f(y)
    zn=y-mp.e
    tgt=Th(zn,g)+h
    z=zn/(1-h*a2*zn)                      # exact for the leading term w -> w+h
    for _ in range(60):                   # Newton on Theta(z)=tgt
        F=Th(z,g)-tgt; dF=1/(a2*z**2)+beta/z+g
        dz=F/dF; z=z-dz
        if abs(dz)<abs(z)*mpf(10)**(-25): break
    w=mp.e+z
    for _ in range(n): w=finv(w)
    return w,beta,g,zn,z

q=mpf('0.5'); ap=a_plus(q)
print("q=0.5, a_+(q)=%s" % nstr(ap,15))
print()
print("=== (3b) parabolic tetration T_{a_+}(h) (Fatou), Richardson in n ===")
for h in [mpf('0.5'), mpf(1), mpf('1.5'), mpf(2), mpf(3)]:
    v1,beta,g,zn1,zz1=T_parabolic(q,h,3000); v2,_,_,zn2,zz2=T_parabolic(q,h,6000)
    print("  h=%-5s T=%s (n=3k)  %s (n=6k)  Rich=%s" %
          (nstr(h,3), nstr(v1,14), nstr(v2,14), nstr(2*v2-v1,14)))
print("  beta=%s  gamma=%s  z_n(3k)=%s z(3k)=%s" % (nstr(beta,10), nstr(g,10), nstr(zn1,8), nstr(zz1,8)))
print("  check T(1)-a_+ = ", nstr(T_parabolic(q,mpf(1),6000)[0]-ap,4), " T(0)-1 = ", nstr(T_parabolic(q,mpf(0),6000)[0]-1,4))
print()
print("=== (3c) T_q(a,h) as a -> a_+(q)^-  (fixed h) ===")
hs=[mpf('0.5'), mpf('1.5'), mpf('2.5')]
print("%-10s %-12s %-10s %s" % ("eps=a_+-a","lambda","n","T(h) for h=0.5, 1.5, 2.5"))
for ev in ['1e-1','1e-2','1e-3','1e-4','1e-5','1e-6']:
    eps=mpf(ev); a=ap-eps; L=Lfix(q,a); lm=lam_of(q,a,L)
    n=int(30/(1-lm))+100; n=min(n,120000)
    vals=[]
    for h in hs:
        v,_=T_attracting(q,a,h,n); vals.append(v)
    print("%-10s %-12s %-10d %s" % (ev, nstr(lm,9), n, "  ".join(nstr(v,12) for v in vals)))
print()
pv=[2*T_parabolic(q,h,12000)[0]-T_parabolic(q,h,6000)[0] for h in hs]
print("parabolic  %-12s %-10s %s" % ("1", "-", "  ".join(nstr(v,12) for v in pv)))
