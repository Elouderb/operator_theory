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
print("=== Cor 2.4: dn_min/dq formula vs numeric derivative; N>A^2 ===")
for q in [mpf(x) for x in ['0.05','0.2','0.5','0.65','0.653','0.8','0.95','0.99']]:
    N=nmin(q); A=astar(q)
    pred=(1+al(q))*(N-A**2)/Phip(q,N)
    num=diff(lambda t: nmin(t), q)
    print("  q=%.3f n_min=%.12f  pred=%.12f num=%.12f rel=%.2e  N-A^2=%.3e"%(
      float(q),float(N),float(pred),float(num),float(abs(pred-num)/abs(num)),float(N-A**2)))
print("  limits: q=1e-8 n_min=%.4e ; q=1-1e-10 n_min=%.14f (e^{-1/e}=%.14f)"%(
  float(nmin(mpf('1e-8'))),float(nmin(1-mpf('1e-10'))),float(exp(-1/mp.e))))
print("  monotone check:", all(nmin(mpf(a))<nmin(mpf(b)) for a,b in [('0.01','0.02'),('0.1','0.2'),('0.5','0.51'),('0.9','0.95'),('0.99','0.995')]))
print("  n_min < e^{-1/e} for all sampled q:", all(nmin(mpf(str(x)))<exp(-1/mp.e) for x in [0.01,0.1,0.3,0.5,0.7,0.9,0.99,0.9999]))
print("=== Thm 3.1: d/dq rho_{1+q}(n) ===")
def rho1(q,n): return Phiinv(q,Phi(q,n)/2)
for n in [mpf(x) for x in ['0.01','0.5','1','2','3.99','4','4.01','9','16','100','1e4']]:
    for q in [mpf('0.3'),mpf('0.7')]:
        a=rho1(q,n)
        f1=(2*a-n)/(2*q*Phip(q,a)); f2=log(n/a**2)/(2*(1-q)*Phip(q,a))
        num=diff(lambda t: rho1(t,n), q)
        s=1 if num>0 else (-1 if num<0 else 0)
        exp_s = 1 if n<4 else (-1 if n>4 else 0)
        ok = (abs(f1-num)<mpf('1e-25')*max(1,abs(num))) and (abs(f2-num)<mpf('1e-25')*max(1,abs(num)))
        print("   n=%-8s q=%.1f d=%.6e f1ok=%s f2ok=%s signOK=%s"%(float(n),float(q),float(num),abs(f1-num)<mpf('1e-20'),abs(f2-num)<mpf('1e-20'),s==exp_s or (exp_s==0 and abs(num)<mpf('1e-30'))))
