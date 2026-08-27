#!/usr/bin/env python
"""Card e22b8247 (3, Q2): rate of T_q(a,h) -> T_{a_+(q)}(h) as a -> a_+^-, for q=0.5 and q=1."""
from mpmath import mp, mpf, lambertw, log, exp, e as E, re, nstr
mp.dps = 45
def al(q):     return (1-q)/q
def Phi(q,x):  return (1-q)*x+q*log(x)
def C(q,a):    return al(q)*(a-1)+log(a)
def a_plus(q): A=al(q); return re(lambertw(A*exp(A+1/E))/A)
def Lfix(q,a): return re(exp(-lambertw(-C(q,a))))
def lam_of(q,a,L): return L*(q*C(q,a)+1-q)/((1-q)*L+q)
def maps(q,a):
    A=al(q); c=Phi(q,a)/q; Pa=Phi(q,a)
    return (lambda y: re(lambertw(A*exp(c*y))/A)), (lambda z: Phi(q,z)/Pa)
def T_att(q,a,h):
    f,finv=maps(q,a); L=Lfix(q,a); lm=lam_of(q,a,L)
    n=int(mp.dps*0.45*log(10)/(-log(lm)))+20
    y=mpf(1)
    for _ in range(n): y=f(y)
    z=L+lm**h*(y-L)
    for _ in range(n): z=finv(z)
    return z,lm,n
def T_par(q,h,n=8000):
    ap=a_plus(q); f,finv=maps(q,ap); c=Phi(q,ap)/q
    a2=1/(2*c*mp.e**2); a3=1/(2*c**2*mp.e**4)-1/(3*c*mp.e**3); beta=1-a3/a2**2
    def Th(z,g): return -1/(a2*z)+beta*log(-z)+g*z
    z0=mpf('-1e-4')
    g=mpf(0)
    for _ in range(80):
        F=Th(f(mp.e+z0)-mp.e,g)-Th(z0,g)-1
        g2=g+mpf('1e-8'); F2=Th(f(mp.e+z0)-mp.e,g2)-Th(z0,g2)-1
        d=(F2-F)/mpf('1e-8'); g=g-F/d
        if abs(F)<mpf(10)**(-35): break
    y=mpf(1)
    for _ in range(n): y=f(y)
    zn=y-mp.e; tgt=Th(zn,g)+h; z=zn/(1-h*a2*zn)
    for _ in range(80):
        F=Th(z,g)-tgt; dF=1/(a2*z**2)+beta/z+g; dz=F/dF; z=z-dz
        if abs(dz)<abs(z)*mpf(10)**(-38): break
    w=mp.e+z
    for _ in range(n): w=finv(w)
    return w,beta,g,ap

for qv in ['0.5','1']:
    q=mpf(qv) if qv!='1' else mpf(1)
    if qv=='1':
        # q=1 handled with al->0 limit: use q very close? no: use exact classical maps
        ap=mp.e**(1/mp.e)
        def maps1(a): return (lambda y: a**y), (lambda z: log(z)/log(a))
        def T_att1(a,h):
            f,finv=maps1(a); L=re(exp(-lambertw(-log(a)))); lm=L*log(a)
            n=int(mp.dps*0.45*log(10)/(-log(lm)))+20
            y=mpf(1)
            for _ in range(n): y=f(y)
            z=L+lm**h*(y-L)
            for _ in range(n): z=finv(z)
            return z,lm,n
        def T_par1(h,n=8000):
            f,finv=maps1(ap); a2=1/(2*mp.e); a3=1/(6*mp.e**2); beta=1-a3/a2**2
            def Th(z): return -1/(a2*z)+beta*log(-z)
            y=mpf(1)
            for _ in range(n): y=f(y)
            zn=y-mp.e; tgt=Th(zn)+h; z=zn/(1-h*a2*zn)
            for _ in range(80):
                F=Th(z)-tgt; dF=1/(a2*z**2)+beta/z; dz=F/dF; z=z-dz
                if abs(dz)<abs(z)*mpf(10)**(-38): break
            w=mp.e+z
            for _ in range(n): w=finv(w)
            return w,beta
    print("=== q=%s,  a_+ = %s ===" % (qv, nstr(ap if qv=='1' else a_plus(q),14)))
    h=mpf('1.5')
    Tp = T_par1(h)[0] if qv=='1' else T_par(q,h)[0]
    print("  parabolic T_{a_+}(1.5) = %s" % nstr(Tp,18))
    prev=None
    for ev in ['1e-2','1e-3','1e-4','1e-5','1e-6']:
        eps=mpf(ev); a=(ap if qv=='1' else a_plus(q))-eps
        v,lm,n=(T_att1(a,h) if qv=='1' else T_att(q,a,h))
        d=v-Tp
        rat = "" if prev is None else "  ratio=%.3f" % float(prev/d)
        print("   eps=%-6s lam=%-14s n=%-7d T=%-20s  T-Tpar=%+.6e%s"
              % (ev, nstr(lm,10), n, nstr(v,16), float(d), rat))
        prev=d
    print()
