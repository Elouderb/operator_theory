from mpmath import mp, mpf, log, exp, sqrt, lambertw, findroot, mpmathify
mp.dps=40
def al(q): return (1-q)/q
def Phi(q,x): return (1-q)*x+q*log(x)
def Phiinv(q,s):
    a=al(q); return lambertw(a*exp(s/q))/a
def A(q,a,b): return Phiinv(q,Phi(q,a)+Phi(q,b))
def M(q,a,b): return Phiinv(q,b*Phi(q,a))
def rho1(q,n): return Phiinv(q,Phi(q,n)/2)
def rho1W(q,n):
    a=al(q); return lambertw(a*sqrt(n)*exp(a*n/2))/a
qs=[mpf('0.05'),mpf('0.2'),mpf('0.5'),mpf('0.8'),mpf('0.95')]
ns=[mpf('0.01'),mpf('0.3'),mpf('1'),mpf('2'),mpf('3.9'),mpf('4'),mpf('4.1'),mpf('10'),mpf('100'),mpf('1e6')]
print("=== Thm 1.1: closed form vs direct root of A_q(a,a)=n, and W-form ===")
bad=0
for q in qs:
    for n in ns:
        a=rho1(q,n)
        # direct solve
        f=lambda x: A(q,x,x)-n
        try:
            r=findroot(f, a*mpf('1.001'))
        except Exception as e:
            r=mpmathify('nan')
        d1=abs(r-a); d2=abs(rho1W(q,n)-a)
        if d1>mpf('1e-30') or d2>mpf('1e-30'):
            bad+=1; print("  MISMATCH q=%s n=%s a=%s direct=%s W=%s"%(q,n,a,r,rho1W(q,n)))
print("  mismatches:",bad)
print("=== Prop 1.3 sandwich ===")
for q in qs:
    for n in ns:
        a=rho1(q,n); lo=min(sqrt(n),n/2); hi=max(sqrt(n),n/2)
        ok = (lo<a<hi) if n!=4 else (abs(a-2)<mpf('1e-35'))
        if not ok: print("  FAIL q=%s n=%s a=%s [%s,%s]"%(q,n,a,lo,hi))
print("  done")
print("=== Thm 1.1(4) endpoints ===")
for n in [mpf('0.3'),mpf('10')]:
    print("  n=%s q=1e-8 -> %s (n/2=%s) ; q=1-1e-8 -> %s (sqrt=%s)"%(n,rho1(mpf('1e-8'),n),n/2,rho1(1-mpf('1e-10'),n),sqrt(n)))
