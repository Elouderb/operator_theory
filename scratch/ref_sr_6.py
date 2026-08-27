from mpmath import mp, mpf, log, exp, sqrt, lambertw, findroot, diff
mp.dps=40
def al(q): return (1-q)/q
def Phi(q,x): return (1-q)*x+q*log(x)
def Phip(q,x): return (1-q)+q/x
def Phiinv(q,s):
    a=al(q); return lambertw(a*exp(s/q))/a
def A(q,a,b): return Phiinv(q,Phi(q,a)+Phi(q,b))
def M(q,a,b): return Phiinv(q,b*Phi(q,a))
def S(q,a): return a*Phi(q,a)
def Sp(q,a): return 2*(1-q)*a+q*log(a)+q
def astar(q):
    a=al(q); return lambertw(2*a/exp(1))/(2*a)
def eqv(q): return lambertw(al(q))/al(q)
print("=== Thm 5.1 / 5.4: exact identities ===")
for q in [mpf('0.001'),mpf('0.2'),mpf('0.5'),mpf('0.8'),mpf('0.999')]:
    print("  q=%-6s 2Phi(2)-Phi(4)=%.3e  A(2,2)=%.30f M(2,2)=%.30f M(1,1)=%.20f"%(
      float(q),float(2*Phi(q,2)-Phi(q,4)),float(A(q,2,2)),float(M(q,2,2)),float(M(q,1,1))))
print("  T_q(a,1)=M(a,1)=a check:", [float(M(mpf('0.4'),x,1)-x) for x in [mpf('0.5'),mpf('2'),mpf('7')]])
print("  T_q(2,2)=M(2,M(2,1))=", [float(M(q,2,M(q,2,1))) for q in [mpf('0.2'),mpf('0.7')]])
print("  a=1 degenerate: 1+1=2 != 1 ->  (1,1) not in L1:", float(A(mpf('0.5'),1,1)))
print("  other soln of 2a=a^2 with a>0? a=2 only (a=0 excluded).")
print("=== Prop 6.1 / 6.2 / 6.3 spot checks ===")
q=mpf('0.37')
for a,b,c in [(mpf('1.7'),mpf('2.3'),mpf('0.4')),(mpf('0.6'),mpf('-1.2'),mpf('3'))]:
    print("  M(M(a,b),c)-M(a,bc)=%.2e"%float(M(q,M(q,a,b),c)-M(q,a,b*c)))
for n in [mpf('0.5'),mpf('4'),mpf('30')]:
    print("  rho1(%s) vs M(n,1/2): %.2e ; A(a,a)=M(a,2) err %.2e"%(
      float(n),float(Phiinv(q,Phi(q,n)/2)-M(q,n,mpf('0.5'))),float(A(q,n,n)-M(q,n,2))))
print("=== Prop 2.6.1 reduction u e^{u-lam/u}=alpha ===")
def rho2(q,n):
    c=Phi(q,n); A0=astar(q); lo=A0; hi=max(mpf('2'),2*sqrt(n)+2)
    while S(q,hi)-c<0: hi*=2
    flo=S(q,lo)-c
    for _ in range(400):
        m=(lo+hi)/2; fm=S(q,m)-c
        if flo*fm<=0: hi=m
        else: lo=m; flo=fm
    return (lo+hi)/2
for q in [mpf('0.25'),mpf('0.75')]:
    for n in [mpf('1.5'),mpf('4'),mpf('50')]:
        a=rho2(q,n); u=al(q)*a; lam=(1-q)*Phi(q,n)/q**2
        print("  q=%.2f n=%-5s u e^{u-lam/u}-alpha = %.2e"%(float(q),float(n),float(u*exp(u-lam/u)-al(q))))
    # lambda=0 case n=e_q
    n=eqv(q); lam=(1-q)*Phi(q,n)/q**2
    print("  q=%.2f n=e_q -> lambda=%.2e  root a=%.20f e_q=%.20f (Lambert-solvable!)"%(float(q),float(lam),float(rho2(q,n)),float(eqv(q))))
print("=== Rem 2.6.2 series at n=4 ===")
for q in [mpf('0.001'),mpf('0.4'),mpf('0.999')]:
    pred=Phip(q,4)/Sp(q,2); num=diff(lambda t: rho2(q,t), mpf('4'))
    print("  q=%.3f pred=%.15f num=%.15f  (q->0:0.25, q->1:%.15f)"%(float(q),float(pred),float(num),float(1/(4*(1+log(2))))))
print("=== Cor 1.4 asymptotics ===")
def rho1(q,n): return Phiinv(q,Phi(q,n)/2)
for q in [mpf('0.3'),mpf('0.8')]:
    k=q/(1-q); a_=al(q)
    for n in [mpf('1e6'),mpf('1e12')]:
        r=rho1(q,n); print("  q=%.1f n=%.0e  rho-(n/2-k/2 ln n+k ln2)=%.3e"%(float(q),float(n),float(r-(n/2-k/2*log(n)+k*log(2)))))
    for n in [mpf('1e-6'),mpf('1e-10')]:
        r=rho1(q,n); print("  q=%.1f n=%.0e  rho/(sqrt n (1-alpha sqrt n))-1=%.3e"%(float(q),float(n),float(r/(sqrt(n)*(1-a_*sqrt(n)))-1)))
