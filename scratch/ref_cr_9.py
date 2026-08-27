"""Referee check 9: Thm 5.1-5.7 (corner). Taylor coefficients by Cauchy integral vs closed forms."""
from mpmath import mp, mpf, mpc, log, exp, pi, e, findroot, fabs, quad, mpmathify
mp.dps = 40
def al(q): return (1-q)/q
def yA(q,a,b,y0=None):   # germ near q=1: (1-q)(y-s)+q ln(y/p)=0
    s=mpf(a)+b; p=mpf(a)*b
    return findroot(lambda y:(1-q)*(y-s)+q*log(y/p), y0 if y0 is not None else mpc(p))
def yM(q,a,b,y0=None):   # germ near q=0: (1-q)(y-p)+q(ln y - b ln a)=0
    p=mpf(a)*b
    return findroot(lambda y:(1-q)*(y-p)+q*(log(y)-b*log(mpf(a))), y0 if y0 is not None else mpc(p))
def taylor(f,center,rho,n,N=240):
    c=[]
    for k in range(n+1):
        S=mpc(0)
        for j in range(N):
            th=2*pi*mpf(j)/N; z=center+rho*exp(mpc(0,1)*th)
            S+=f(z)*exp(-mpc(0,1)*k*th)
        c.append(S/(N*rho**k))
    return c
def closed(a,b):
    a=mpf(a); b=mpf(b); p=a*b; s=a+b; lam=b*log(a)-log(p)
    c1=p*(p-s); c2=c1*(p-1)+c1**2/(2*p); c3=c2*(p-1)+c1*c2/p-c1**3/(3*p**2)+c1**2/(2*p)
    d1=lam; d2=lam*(p-1)/p; d3=lam/(2*p**2)*(2*(p-1)**2+lam)
    return (c1,c2,c3,d1,d2,d3,p,s,lam)
print("== Thm 5.3: closed forms vs Cauchy-Taylor ==")
for (a,b,rho) in [(2,3,'0.05'),(1.7,4.1,'0.03'),(0.7,0.4,'0.05'),(mpf('0.3632487581859'),mpf('1.29644489472'),'0.05')]:
    rho=mpf(rho); c1,c2,c3,d1,d2,d3,p,s,lam=closed(a,b)
    tA=taylor(lambda q: yA(q,a,b), mpf(1), rho, 3)
    tM=taylor(lambda q: yM(q,a,b), mpf(0), rho, 3)
    print(f"  (a,b)=({mp.nstr(mpf(a),10)},{mp.nstr(mpf(b),10)}) p={mp.nstr(p,8)}")
    print(f"    c1 {mp.nstr(c1,12)} vs {mp.nstr(tA[1].real,12)} | c2 {mp.nstr(c2,12)} vs {mp.nstr(tA[2].real,12)} | c3 {mp.nstr(c3,12)} vs {mp.nstr(tA[3].real,12)}")
    print(f"    d1 {mp.nstr(d1,12)} vs {mp.nstr(tM[1].real,12)} | d2 {mp.nstr(d2,12)} vs {mp.nstr(tM[2].real,12)} | d3 {mp.nstr(d3,12)} vs {mp.nstr(tM[3].real,12)}")
    print(f"    y_A(1)={mp.nstr(tA[0],10)}  y_M(0)={mp.nstr(tM[0],10)}  (=p)")
print("\n== Thm 5.5/5.6: the second C^2 point ==")
def Lu(a,b): a=mpf(a);b=mpf(b);p=a*b; return p*(p-a-b)
def Rv(a,b): a=mpf(a);b=mpf(b); return (b-1)*log(a)-log(b)
def F(a,b):
    p=a*b; lam=Rv(a,b)
    return [Lu(a,b)-lam, lam+2*(p-1)**2]
sol=findroot(F,(mpf("0.3632"),mpf("1.2964")))
a2,b2=sol[0],sol[1]
print("  (a2,b2) =", mp.nstr(a2,18), mp.nstr(b2,18))
print("  file says 0.363248758185884 , 1.2964448947267")
p2=a2*b2; lam2=Rv(a2,b2)
print(f"  p={mp.nstr(p2,18)}  (file 0.4709319981)   Lu={mp.nstr(Lu(a2,b2),15)} Rv={mp.nstr(lam2,15)} (file -0.5598259013)")
print(f"  lam + 2(p-1)^2 = {mp.nstr(lam2+2*(p2-1)**2,3)}")
c1,c2,c3,d1,d2,d3,p,s,lam=closed(a2,b2)
print(f"  c1={mp.nstr(c1,15)} d1={mp.nstr(d1,15)}  c2={mp.nstr(c2,15)} d2={mp.nstr(d2,15)}")
print(f"  c3={mp.nstr(c3,18)} (file -0.483947919104458)   d3={mp.nstr(d3,3)}")
print(f"  closed form 4(p-1)^5(2p+1)/(3p^2) = {mp.nstr(4*(p-1)**5*(2*p+1)/(3*p**2),18)}")
print("\n== Thm 5.4: Gamma points ==")
for (a,bg) in [(1.5,2.86),(0.1,1.03),(0.1,25.9),(0.2,1.09),(0.3,1.19),(0.45,1.62),(0.47,1.88),(0.47,2.22),(1.025,38.2),(1.2,5.3),(2,2),(3,1.5),(6,1.2),(20,1.05)]:
    try:
        bb=findroot(lambda B: Lu(a,B)-Rv(a,B), mpf(bg))
        print(f"  a={a:<8} b={mp.nstr(bb,12)}   Lu=Rv={mp.nstr(Lu(a,bb),10)}   on L1? {mp.nstr(mpf(a)*bb-mpf(a)-bb,3)}")
    except Exception as ex: print(f"  a={a}: no root near {bg} ({ex})")
print("\n== Thm 5.7 / Rem 5.8 ==")
g=lambda t:(1/t-1)*log(1+t)+log(t)
for t in ['0.25','0.5','0.9','1','1.1','2','5','20','200']:
    print(f"  g({t}) = {mp.nstr(g(mpf(t)),10)}")
print("  unique positive root:", mp.nstr(findroot(g,mpf('1.2')),20))
print("\n== Cor 5.12 ratios ==")
for (a,b) in [(2,3),(1.7,4.1)]:
    print(f"  ({a},{b}): Lu/Rv = {mp.nstr(Lu(a,b)/Rv(a,b),10)}")
