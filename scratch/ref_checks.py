from mpmath import mp, mpf, gamma, log, psi, digamma, exp, pi, cos, sin, findroot, lambertw, euler
mp.dps=30
def Phi(q,x): return (1-q)*x+q*log(x)
def Phinv(q,s):
    a=(1-q)/q
    return lambertw(a*exp(s/q))/a
def Fq(q,x): return Phinv(q,(1-q)*x*(x+1)/2+q*log(gamma(x+1)))
def fq(q,x): return (1-q)*x*(x-1)/2+q*log(gamma(x))
def fq2(q,x): return (1-q)+q*psi(1,x)
def fq3(q,x): return q*psi(2,x)
def delta(q,x): return -q*psi(2,x)

print("=== 1. gamma threshold for unit shift ===")
thr=1/(1+2*euler); print("1/(1+2gamma) =",mp.nstr(thr,10))
for q in [0.46,0.4642,0.5,0.9]:
    q=mpf(q); print(" q=",q," f_q'(1)=",mp.nstr((1-q)*(1-mpf(1)/2)+q*digamma(1),8))

print("=== 2. Prop G endpoint eps=(1-q)/4pi^2: min F'' on (0,20) ===")
for q in [0.1,0.5,0.9,0.99]:
    q=mpf(q); eps=(1-q)/(4*pi**2)
    m=min((fq2(q,mpf(x)/200)-4*pi**2*eps*cos(2*pi*mpf(x)/200)) for x in range(1,4001))
    print("  q=",q," eps=",mp.nstr(eps,6)," min F''=",mp.nstr(m,6))
print("  ...and G(4): F'(x) for x in [1,2] vs [2,inf), q=0.9, eps=endpoint")
q=mpf('0.9'); eps=(1-q)/(4*pi**2)
for x in ['1.0','1.2','1.5','2.0','2.5','3.0']:
    x=mpf(x); Fp=(1-q)*(x-mpf(1)/2)+q*digamma(x)-2*pi*eps*sin(2*pi*x)
    print("    x=",x," F'=",mp.nstr(Fp,6))

print("=== 3. Theorem S bound at two points ===")
for q,xs in [(mpf('0.25'),[3,20,200,2000]),(mpf('0.9'),[3,20,200]),(mpf('0.5'),[3,50])]:
    k=q/(1-q)
    for x in xs:
        x=mpf(x); y=Fq(q,x)
        S=x*(x+1)/2+k*((x-mpf(3)/2)*log(x)-x+log(8*pi)/2)
        R=y-S
        lo=-k*(1+2*k*log(x))/x; hi=-k*(mpf(11)/(12*x)-1/(2*x**2))
        asy=-2*k**2*log(x)/x-k*(mpf(11)/12-2*k)/x
        ok = (lo<=R<=hi)
        print("  q=",q,"x=",x," R=",mp.nstr(R,6)," in [",mp.nstr(lo,6),",",mp.nstr(hi,6),"] ->",ok," asym=",mp.nstr(asy,6))
        # exact identity (1)
        ex=k*(log(gamma(x+1))-(x+mpf(1)/2)*log(x)+x-log(2*pi)/2 - log(2*y/x**2))
        print("        exact-(1) residual:",mp.nstr(R-ex,5))
