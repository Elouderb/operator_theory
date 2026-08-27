from mpmath import mp, mpf, findroot, log, exp, sqrt, lambertw, diff
mp.dps=30
def mk(P0,P1):
    def Phi(t,x): return (1-t)*P0(x)+t*P1(x)
    return Phi
def Ainv(Phi,t,val,guess):
    return findroot(lambda y: Phi(t,y)-val, guess)
# generic pencil: Phi0 = sqrt(x), Phi1 = ln x   (I0=(0,inf), I1=R)
P0=lambda x: sqrt(x); P1=lambda x: log(x)
Phi=mk(P0,P1); u=lambda x: P1(x)-P0(x)
def A(t,a,b):
    v=Phi(t,a)+Phi(t,b)
    return Ainv(Phi,t,v, max(a,b)*2)
def M(t,a,b):
    v=b*Phi(t,a)
    return Ainv(Phi,t,v, a**b if a**b<1e6 else mpf(2))
for t in ['0.15','0.5','0.85']:
    t=mpf(t)
    for (a,b) in [(mpf('1.7'),mpf('2.3')),(mpf('0.6'),mpf('4.1'))]:
        y=A(t,a,b); z=M(t,a,b)
        N=u(a)+u(b)-u(y); N2=b*u(a)-u(z)
        dA=diff(lambda s: A(s,a,b), t); dM=diff(lambda s: M(s,a,b), t)
        Ppr=lambda t,x: diff(lambda xx: Phi(t,xx), x)
        print(t,a,b,"strip1 relerr",mp.nstr(abs(dA-N/Ppr(t,y))/abs(dA),3),
                  "strip2 relerr",mp.nstr(abs(dM-N2/Ppr(t,z))/abs(dM),3))
        D0=P0(a)+P0(b)-P0(y); D1=P1(a)+P1(b)-P1(y)
        print("   (2.1)",mp.nstr((1-t)*D0+t*D1,3),"(2.2)",mp.nstr(N-(D1-D0),3),
              "(2.3)",mp.nstr(N-D1/(1-t),3),mp.nstr(N+D0/t,3))
# Lambert inverse for pencil 2
P0b=lambda x:-1/x; P1b=log
Phib=mk(P0b,P1b)
worst=0
for t in ['0.2','0.5','0.9']:
    t=mpf(t)
    for s in ['-3','0.4','2.5']:
        s=mpf(s)
        x=(1-t)/(t*lambertw((1-t)/t*exp(-s/t)))
        worst=max(worst,abs(Phib(t,x)-s))
print("Lambert inverse worst residual:",mp.nstr(worst,3))
