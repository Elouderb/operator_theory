from mpmath import mp, mpf, log, exp, sqrt, lambertw
mp.dps=30
def al(q): return (1-q)/q
def Phi(q,x): return (1-q)*x+q*log(x)
def Phip(q,x): return (1-q)+q/x
def Phiinv(q,s):
    a=al(q); return lambertw(a*exp(s/q))/a
def S(q,a): return a*Phi(q,a)
def astar(q):
    a=al(q); return lambertw(2*a/exp(1))/(2*a)
def eqv(q): return lambertw(al(q))/al(q)
def rho2(q,n):
    c=Phi(q,n); A0=astar(q); lo=A0; hi=max(mpf('2'),2*sqrt(n)+2)
    while S(q,hi)-c<0: hi*=2
    flo=S(q,lo)-c
    for _ in range(300):
        m=(lo+hi)/2; fm=S(q,m)-c
        if flo*fm<=0: hi=m
        else: lo=m; flo=fm
    return (lo+hi)/2
print("a_+(q) = Phi_q^{-1}((1-q)+q/e)  [tangency at L=e]")
for q in [mpf('0.2'),mpf('0.5'),mpf('0.8')]:
    ap=Phiinv(q,(1-q)+q/exp(1))
    print("  q=%.1f  e_q=%.5f (paper %s)  a_+=%.6f (paper %s)"%(float(q),float(eqv(q)),
      {0.2:'0.30054',0.5:'0.56714',0.8:'0.81555'}[float(q)], float(ap),
      {0.2:'1.074099',0.5:'1.192134',0.8:'1.330200'}[float(q)]))
    a=1+(ap-1)/2
    print("       a=1+.5(a_+-1)=%.5f (paper %s)  M_q(a,a)=T_q(a,2)=%.9f"%(float(a),
      {0.2:'1.03705',0.5:'1.09607',0.8:'1.16510'}[float(q)], float(Phiinv(q,S(q,a)))))
print("Prop 6.4 numeric claim: q=0.8, n=1.2642 -> rho_{2+q}(n)=?")
print("  rho=%.6f (paper 1.18400)"%float(rho2(mpf('0.8'),mpf('1.2642'))))
