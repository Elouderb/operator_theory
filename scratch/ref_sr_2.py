from mpmath import mp, mpf, log, exp, sqrt, lambertw, findroot, diff, linspace
mp.dps=40
def al(q): return (1-q)/q
def Phi(q,x): return (1-q)*x+q*log(x)
def Phiinv(q,s):
    a=al(q); return lambertw(a*exp(s/q))/a
def S(q,a): return a*Phi(q,a)
def Sp(q,a): return 2*(1-q)*a+q*log(a)+q
def Spp(q,a): return 2*(1-q)+q/a
def astar(q):
    a=al(q); return lambertw(2*a/exp(1))/(2*a)
def mq(q):
    A=astar(q); return -(A**2)*((1-q)+q/A)
def eq(q): return lambertw(al(q))/al(q)
def nmin(q): return Phiinv(q,mq(q))
qs=[mpf(x) for x in ['0.05','0.2','0.35','0.5','0.65','0.8','0.95','0.999']]
print("=== Prop 2.2: a* critical, S''>0, m_q, a*<1/e, a*<e_q ===")
for q in qs:
    A=astar(q)
    print("  q=%.3f a*=%.12f S'(a*)=%.2e  a*<1/e:%s  a*<e_q:%s  m_q=%.12f  S(a*)-m=%.2e Spp>0:%s"%(
      float(q),float(A),float(Sp(q,A)),A<1/mp.e, A<eq(q), float(mq(q)), float(S(q,A)-mq(q)), Spp(q,A)>0))
print("  limits: q->0 a*=%.3e m=%.3e ; q->1 a*=%.12f (1/e=%.12f) m=%.12f"%(
  float(astar(mpf('1e-6'))),float(mq(mpf('1e-6'))),float(astar(1-mpf('1e-10'))),float(1/mp.e),float(mq(1-mpf('1e-10')))))
print("=== Thm 2.3: root counting for S_q(a)=Phi_q(n) ===")
def count_roots(q,n):
    c=Phi(q,n); A=astar(q); roots=[]
    # decreasing branch (0,A], increasing [A,inf)
    if c<mq(q): return []
    if abs(c-mq(q))<mpf('1e-35'): return [A]
    # left
    try:
        if c<0:
            r=findroot(lambda x: S(q,x)-c, A/2, solver='bisect', tol=mpf('1e-60')) if False else None
    except: pass
    # bisection manual
    def bis(lo,hi):
        flo=S(q,lo)-c; fhi=S(q,hi)-c
        if flo*fhi>0: return None
        for _ in range(400):
            m=(lo+hi)/2; fm=S(q,m)-c
            if flo*fm<=0: hi=m; fhi=fm
            else: lo=m; flo=fm
        return (lo+hi)/2
    l=bis(mpf('1e-35'),A)
    r=bis(A,mpf('1e12'))
    for x in (l,r):
        if x is not None and abs(x-A)>mpf('1e-20'): roots.append(x)
    if l is not None and r is not None and abs(l-A)<=mpf('1e-20'): roots.append(A)
    return roots
for q in [mpf('0.2'),mpf('0.5'),mpf('0.8')]:
    N=nmin(q); E=eq(q)
    tests=[N*mpf('0.5'),N*mpf('0.999'),N,N*mpf('1.0001'),(N+E)/2,E*mpf('0.999'),E,E*mpf('1.001'),mpf('1'),mpf('4'),mpf('100')]
    print("  q=%.2f n_min=%.10f e_q=%.10f"%(float(q),float(N),float(E)))
    for n in tests:
        rs=count_roots(q,n)
        # verify each root
        chk=max([abs(Phiinv(q,S(q,r))-n) for r in rs]) if rs else 0
        print("     n=%.10f -> %d roots %s  maxerr=%.1e"%(float(n),len(rs),[float(x) for x in rs],float(chk)))
