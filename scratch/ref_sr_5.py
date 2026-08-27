from mpmath import mp, mpf, log, exp, sqrt, lambertw, findroot
mp.dps=60
def al(q): return (1-q)/q
def Phi(q,x): return (1-q)*x+q*log(x)
def Phip(q,x): return (1-q)+q/x
def Phiinv(q,s):
    a=al(q); return lambertw(a*exp(s/q))/a
def S(q,a): return a*Phi(q,a)
def Sp(q,a): return 2*(1-q)*a+q*log(a)+q
def Spp(q,a): return 2*(1-q)+q/a
def astar(q):
    a=al(q); return lambertw(2*a/exp(1))/(2*a)
def mq(q):
    A=astar(q); return -(A**2)*Phip(q,A)
def eqv(q): return lambertw(al(q))/al(q)
def nmin(q): return Phiinv(q,mq(q))
def rho2(q,n,lo=None,hi=None):
    c=Phi(q,n); A=astar(q)
    lo=A if lo is None else lo; hi=max(mpf('2'),2*sqrt(n)+2) if hi is None else hi
    while S(q,hi)-c<0: hi*=2
    flo=S(q,lo)-c
    for _ in range(600):
        m=(lo+hi)/2; fm=S(q,m)-c
        if flo*fm<=0: hi=m
        else: lo=m; flo=fm
    return (lo+hi)/2
def rho2m(q,n):
    c=Phi(q,n); A=astar(q); lo=mpf('1e-50'); hi=A
    flo=S(q,lo)-c
    for _ in range(600):
        m=(lo+hi)/2; fm=S(q,m)-c
        if flo*fm<=0: hi=m
        else: lo=m; flo=fm
    return (lo+hi)/2
print("=== Thm 4.1: rho = sqrt n - (kappa/4) ln n + O(L^2/sqrt n) ===")
for q in [mpf('0.3'),mpf('0.6')]:
    k=q/(1-q)
    print("  q=%s kappa=%.6f"%(q,float(k)))
    prev=None
    for e in [4,6,8,10,12,16]:
        n=mpf(10)**e; L=log(n)
        a=rho2(q,n)
        r1=a-sqrt(n)               # should ~ -k/4 L
        r2=r1+k*L/4                # residual after 2 terms
        scale=L**2/sqrt(n)
        t3=(k**2/32*L**2 + k/2*(1+k/4)*L)/sqrt(n)
        r3=r2-t3
        print("    n=1e%-2d  (a-sqrtn)/L=%.10f  (-k/4=%.10f)  res2=%.4e res2/(L^2/sqrtn)=%.6f  res3=%.4e res3/(L^3/n)=%.4f"%(
          e,float(r1/L),float(-k/4),float(r2),float(r2/scale),float(r3),float(r3/(L**3/n))))
print("=== Thm 4.2(1): fold sqrt branch point ===")
for q in [mpf('0.3'),mpf('0.7')]:
    A=astar(q); N=nmin(q); C=sqrt(2*Phip(q,N)/Spp(q,A))
    for d in [mpf('1e-8'),mpf('1e-12'),mpf('1e-18')]:
        n=N+d
        ap=rho2(q,n); am=rho2m(q,n)
        print("   q=%.1f d=%.0e  (a+-A)/(C sqrt d)=%.10f  (A-a-)/(C sqrt d)=%.10f"%(
          float(q),float(d),float((ap-A)/(C*sqrt(d))),float((A-am)/(C*sqrt(d)))))
print("=== Thm 4.2(2): secondary branch ~ e^{W_{-1}(Phi_q(n)/q)} ===")
for q in [mpf('0.3'),mpf('0.7')]:
    E=eqv(q)
    for d in [mpf('1e-4'),mpf('1e-7'),mpf('1e-10'),mpf('1e-14')]:
        n=E-d
        am=rho2m(q,n); z=Phi(q,n)/q
        pred=exp(lambertw(z,-1))
        print("   q=%.1f e_q-n=%.0e  a-=%.6e pred=%.6e ratio=%.10f  z=%.3e"%(
          float(q),float(d),float(am),float(pred.real),float(am/pred.real),float(z)))
