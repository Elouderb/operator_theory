from mpmath import mp, mpf, findroot, log, exp, quad
mp.dps = 260
a = mpf(13)/10
f = lambda y: exp(y*log(a))
L = findroot(lambda y: f(y)-y, mpf('1.47')); lam = L*log(a)
z = mpf(1)
for _ in range(200): z = f(z)
u0 = (z-L)/lam**200
print("L      =", mp.nstr(L,26), " file 1.470988960090154267887675")
print("lambda =", mp.nstr(lam,26), " file 0.385934936553852874625955")
print("psi(1) =", mp.nstr(u0,26), " file -0.4273567630883134266777489")
mp.dps = 120
L = +L; lam = +lam; u0 = +u0
N = 70
fk = [mp.mpf(0)]*(N+1)
for k in range(1,N+1): fk[k] = L*log(a)**k/mp.factorial(k)
c = [mp.mpf(0)]*(N+1); c[1] = mp.mpf(1)
A = [[mp.mpf(0)]*(N+1) for _ in range(N+2)]; A[1][1] = mp.mpf(1)
for M in range(2,N+1):
    for k in range(2,M+1): A[k][M] = sum(c[j]*A[k-1][M-j] for j in range(1,M))
    c[M] = sum(fk[k]*A[k][M] for k in range(2,M+1))/(lam**M-lam); A[1][M] = c[M]
print("Rest |c60|^-1/60 =", mp.nstr(abs(c[60])**(mpf(-1)/60),6), " file ~3.004")
phi = lambda u: L + sum(c[m]*u**m for m in range(1,N+1))
Tser = lambda t: phi(lam**t*u0)
print("Tser(0)-1 =", mp.nstr(abs(Tser(0)-1),3), "  Tser(1)-a =", mp.nstr(abs(Tser(1)-a),3))
NB = 120
finv = lambda y: log(y)/log(a)
def Tind(t):
    y = L + lam**(NB+t)*u0
    for _ in range(NB): y = finv(y)
    return y
print("Tind(0)-1 =", mp.nstr(abs(Tind(0)-1),3), " Tind(1.7)-Tser(1.7) =", mp.nstr(abs(Tind(mpf('1.7'))-Tser(mpf('1.7'))),3))
def closed(h):
    uh = lam**h*u0
    return L*h + (1/log(lam))*((uh-u0)+sum(c[m]/m*(uh**m-u0**m) for m in range(2,N+1)))
for h in [1,2,5]:
    q1 = quad(Tind,[0,h])
    print("int_0^%d closed=%s indepquad=%s diff=%s" % (h, mp.nstr(closed(h),30), mp.nstr(q1,30), mp.nstr(abs(closed(h)-q1),3)))
print("excess =", mp.nstr((u0+sum(c[m]/m*u0**m for m in range(2,N+1)))/abs(log(lam)),25))
print("file ints: 1.17643857242484993361198507419 2.53837419022088292804237630168 6.88787004399030911240162346160 excess -0.4709193856642029910791018")
