from mpmath import mp, mpf, log, exp, sqrt, lambertw, findroot, diff
mp.dps=50
def al(q): return (1-q)/q
def Phi(q,x): return (1-q)*x+q*log(x)
def Phip(q,x): return (1-q)+q/x
def Phiinv(q,s):
    a=al(q); return lambertw(a*exp(s/q))/a
def S(q,a): return a*Phi(q,a)
def Sp(q,a): return 2*(1-q)*a+q*log(a)+q
def astar(q):
    a=al(q); return lambertw(2*a/exp(1))/(2*a)
def mq(q):
    A=astar(q); return -(A**2)*Phip(q,A)
def eqv(q): return lambertw(al(q))/al(q)
def nmin(q): return Phiinv(q,mq(q))
def rho2(q,n):
    # principal branch: solve S_q(a)=Phi_q(n) on [a*,inf)
    c=Phi(q,n); A=astar(q)
    lo=A; hi=max(mpf('2'),2*sqrt(n)+2)
    while S(q,hi)-c<0: hi*=2
    flo=S(q,lo)-c
    for _ in range(500):
        m=(lo+hi)/2; fm=S(q,m)-c
        if flo*fm<=0: hi=m
        else: lo=m; flo=fm
    return (lo+hi)/2
def a1(n):
    return exp(lambertw(log(n)))
print("=== Thm 3.2: derivative formulas + sign + sandwich ===")
tests=[('0.3',None),('0.5',None),('0.69',None),('0.8',None),('0.999',None),('1',None),('1.001',None),
       ('2',None),('3.99',None),('4',None),('4.01',None),('9',None),('100',None),('1e6',None)]
emin=exp(-1/mp.e)
for ns,_ in tests:
    n=mpf(ns)
    for q in [mpf('0.3'),mpf('0.7')]:
        N=nmin(q)
        if n<=N:
            print("   n=%-8s q=%.1f  OUT OF DOMAIN (n_min=%.6f)"%(ns,float(q),float(N))); continue
        a=rho2(q,n)
        f1=(a**2-n)/(q*Sp(q,a)); f2=(log(n)-a*log(a))/((1-q)*Sp(q,a))
        num=diff(lambda t: rho2(t,n), q)
        pred_sign = 0 if n in (mpf('1'),mpf('4')) else (1 if log(n)*(2-sqrt(n))>0 else -1)
        s=0 if abs(num)<mpf('1e-30') else (1 if num>0 else -1)
        sand=""
        if n>=emin:
            lo=min(sqrt(n),a1(n)); hi=max(sqrt(n),a1(n))
            sand = "in" if (lo<=a<=hi) else "OUT[%.8f,%.8f]"%(float(lo),float(hi))
        else:
            sand = "a<sqrtn:%s"%(a<sqrt(n))
        print("   n=%-8s q=%.1f a=%.10f d=%.4e f1err=%.1e f2err=%.1e sign=%d/%d %s"%(
          ns,float(q),float(a),float(num),float(abs(f1-num)),float(abs(f2-num)),s,pred_sign,sand))
print("=== small n below e^{-1/e}: domain and monotonicity ===")
for ns in ['0.5','0.6','0.65']:
    n=mpf(ns)
    # find q*(n)
    qst=findroot(lambda t: nmin(t)-n, mpf('0.5'))
    print("   n=%s q*=%.10f  a*_{q*}=%.10f sqrt n=%.10f"%(ns,float(qst),float(astar(qst)),float(sqrt(n))))
    for q in [qst*mpf('0.2'),qst*mpf('0.9'),qst*mpf('0.999')]:
        a=rho2(q,n); print("      q=%.6f a=%.10f  in(a*_{q*},sqrt n)=%s"%(float(q),float(a),astar(qst)<a<sqrt(n)))
