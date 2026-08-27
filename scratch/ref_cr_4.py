from mpmath import mp, mpf, mpc, lambertw, log, exp, pi, e, findroot, fabs
mp.dps = 40
def al(q): return (1-q)/q
def zA(q,a,b): A=al(q); return A*a*b*exp(A*(a+b))
def germ_newton(q,a,b,y0):
    A=al(q); rhs=A*(mpf(a)+b)+log(mpc(mpf(a)*b))
    return findroot(lambda y: A*y+log(y)-rhs, y0)
a,b=2,3; rho=mpf('0.15'); N=1200
y=germ_newton(mpc(rho,0),a,b,mpc(5)); ystart=y
marks={}
for n in range(1,N+1):
    q=rho*exp(mpc(0,1)*2*pi*mpf(n)/N); y=germ_newton(q,a,b,y)
    if n%(N//12)==0:
        m=n//(N//12)
        A=al(q); z=zA(q,a,b)
        res=[(fabs(lambertw(z,k)/A-y),k) for k in range(-12,13)]
        res.sort(); marks[m%12]=(res[0][1],res[0][0],res[1][1],res[1][0])
print("fine-step (N=1200) index at the 12 sample points:")
for m in range(12):
    if m in marks:
        k,r,k2,r2=marks[m]; print(f"  n={m:2d}: k={k:3d} (res {mp.nstr(r,3)}), next {k2:3d} (res {mp.nstr(r2,3)})")
print("  loop |Delta| =", mp.nstr(fabs(y-ystart),3))
print()
q=mpf(3)/2
yA=findroot(lambda y: al(q)*y+log(y)-(al(q)*4+log(mpf(4))), mpf('2.2'))
print("A_{1.5}(2,2) by Newton on the real principal root:", mp.nstr(yA,15))
print("             by W_0(z_A)/alpha                  :", mp.nstr(lambertw(zA(q,2,2),0)/al(q),15))
print("residual at 2.18239:", mp.nstr(al(q)*mpf('2.18239')+log(mpf('2.18239'))-(al(q)*4+log(mpf(4))),3))
print("residual at 2.18242:", mp.nstr(al(q)*mpf('2.18242')+log(mpf('2.18242'))-(al(q)*4+log(mpf(4))),3))
