"""Referee check 2: Thm 2.6 (contraction/radius), Rem 2.7 (loop, index swing), Thm 2.8(1) ATTACK."""
from mpmath import mp, mpf, mpc, lambertw, log, exp, pi, e, findroot, fabs, mpmathify
mp.dps = 40
def al(q): return (1-q)/q
def w_of(q): return q/(1-q)
def zA(q,a,b): A=al(q); return A*a*b*exp(A*(a+b))
def r0(a,b):
    s=mpf(a)+b; p=mpf(a)*b; M=fabs(log(p/s))+log(2); return min(s/(2*M), s/4)
def Tfix(w,a,b,ntimes=400):
    s=mpf(a)+b; p=mpf(a)*b; y=mpc(s)
    for _ in range(ntimes): y = s + w*log(p/y)
    return y
def germ_newton(q,a,b,y0):
    A=al(q); rhs=A*(mpf(a)+b)+log(mpc(mpf(a)*b))
    return findroot(lambda y: A*y+log(y)-rhs, y0)

print("== Thm 2.6: r0, and fixed-point iteration converges on |w|=r0 ==")
for (a,b) in [(2,3),(2,2),(1.5,4),(0.7,0.4),(5,1.25),(10,10),(0.3,0.3)]:
    R=r0(a,b); s=mpf(a)+b
    bad=0
    for j in range(12):
        w=R*exp(2j*pi*mpf(j)/12) if False else R*exp(mpc(0,1)*2*pi*mpf(j)/12)
        y=Tfix(w,a,b); res=fabs(y-(s+w*log(mpf(a)*b/y)))
        if res>mpf('1e-30'): bad+=1
    print(f"  ({a},{b}) r0={mp.nstr(R,8)}  s/4={mp.nstr(s/4,6)}  r0<=s/4:{R<=s/4+mpf('1e-30')}  bad={bad}")

print("\n== Rem 2.7: continuation once around |q|=rho returns ==")
def loop_return(a,b,rho,N=400):
    s=mpf(a)+b
    q0=mpc(rho,0); y=germ_newton(q0,a,b,mpc(s)); y_start=y
    for n in range(1,N+1):
        q=rho*exp(mpc(0,1)*2*pi*mpf(n)/N)
        y=germ_newton(q,a,b,y)
    return fabs(y-y_start), y_start
mx=0
for (a,b,rho) in [(2,3,'0.15'),(2,2,'0.10'),(1.5,4,'0.05'),(0.7,0.4,'0.10'),(5,1.25,'0.12')]:
    d,y0=loop_return(a,b,mpf(rho)); mx=max(mx,d)
    print(f"  ({a},{b}) rho={rho}: |Delta|={mp.nstr(d,3)}  y(rho)={mp.nstr(y0,10)}")
print("  max |Delta| =", mp.nstr(mx,3))

print("\n== Rem 2.7: Lambert index along |q|=0.15, (a,b)=(2,3), 12 points ==")
a,b=2,3; rho=mpf('0.15'); s=mpf(5)
y=germ_newton(mpc(rho,0),a,b,mpc(s)); idx=[]
for n in range(12):
    q=rho*exp(mpc(0,1)*2*pi*mpf(n)/12)
    y=germ_newton(q,a,b,y if n else y)
    A=al(q); z=zA(q,a,b); target=A*y
    best=min(range(-40,41), key=lambda k: fabs(lambertw(z,k)-target))
    idx.append(best)
print("  indices:", idx)

print("\n== ATTACK on Thm 2.8(1): (a,b)=(10,10) ==")
a,b=10,10; s=mpf(20)
R=r0(a,b); thr=min(R/2, s/8)
def qk(a,b,k):
    s=mpf(a)+b;p=mpf(a)*b; return s/(s+lambertw(-s/(e*p),k))
q0=qk(a,b,0)
print(f"  r0={mp.nstr(R,8)}  r0/2={mp.nstr(R/2,8)}  s/8={mp.nstr(s/8,6)}  threshold min={mp.nstr(thr,8)}")
print(f"  q_0={mp.nstr(q0,12)}  |q_0|={mp.nstr(fabs(q0),12)}  |q_0| < threshold ? {fabs(q0)<thr}")
print(f"  w(q_0)={mp.nstr(w_of(q0),12)}   |w(q_0)|={mp.nstr(fabs(w_of(q0)),10)}  vs r0={mp.nstr(R,8)}")
print(f"  collision value -1/alpha(q_0) = {mp.nstr(-1/al(q0),12)}")
# track the principal germ along real q from 0.5 up to just below q_0
y=germ_newton(mpf('0.5'),a,b,mpc(s))
print(f"  germ at q=0.5: {mp.nstr(y,12)} (A_0.5(10,10))")
for qq in ['0.9','1.0','1.001','1.002','1.003','1.0035','1.0039','1.00399','1.003999','1.0039998']:
    q=mpf(qq)
    if q==1: y=mpf(a)*b; print(f"  q={qq}: y={mp.nstr(y,12)} (=p)"); continue
    y=germ_newton(q,a,b,y); print(f"  q={qq}: germ y={mp.nstr(y,12)}   -1/alpha={mp.nstr(-1/al(q),12)}")
