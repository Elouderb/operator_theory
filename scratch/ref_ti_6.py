from mpmath import mp, mpf, findroot, log, exp, quad, power
mp.dps = 90
a = mpf(13)/10
f = lambda y: exp(y*log(a))
L = findroot(lambda y: f(y)-y, mpf('1.47'))
lam = L*log(a)
print("L      =", mp.nstr(L, 26));  print("lambda =", mp.nstr(lam, 26))
# psi by the limit
def psi(y, n=200):
    z = y
    for _ in range(n): z = f(z)
    return (z - L)/lam**n
u0 = psi(mpf(1)); print("psi(1) =", mp.nstr(u0, 26))
# Koenigs coefficients c_m via the boxed recursion, f_k = L (ln a)^k / k!
N = 70
fk = [mp.mpf(0)]*(N+1)
for k in range(1, N+1): fk[k] = L*log(a)**k/mp.factorial(k)
c = [mp.mpf(0)]*(N+1); c[1] = mp.mpf(1)
A = [[mp.mpf(0)]*(N+1) for _ in range(N+2)]
A[1][1] = mp.mpf(1)
for M in range(2, N+1):
    for k in range(2, M+1):
        A[k][M] = sum(c[j]*A[k-1][M-j] for j in range(1, M))
    c[M] = sum(fk[k]*A[k][M] for k in range(2, M+1))/(lam**M - lam)
    A[1][M] = c[M]
print("R est |c60|^(-1/60) =", mp.nstr(abs(c[60])**(mpf(-1)/60), 6), " |c_70|=", mp.nstr(abs(c[70]),3))
phi = lambda u: L + sum(c[m]*u**m for m in range(1, N+1))
def Tser(tau): return phi(lam**tau*u0)
print("T(0)-1 =", mp.nstr(Tser(0)-1,3), "  T(1)-a =", mp.nstr(Tser(1)-a,3))
# independent T from the limit-psi, by inversion
def Tinv(tau):
    tgt = lam**tau*u0
    return findroot(lambda y: psi(y)-tgt, L + tgt)
print("Tinv(0.5)-Tser(0.5) =", mp.nstr(abs(Tinv(mpf('0.5'))-Tser(mpf('0.5'))),3))
def closed(h):
    uh = lam**h*u0
    return L*h + (1/log(lam))*((uh-u0) + sum(c[m]/m*(uh**m-u0**m) for m in range(2, N+1)))
for h in [1,2,5]:
    q1 = quad(Tinv, [0,h])
    print("int_0^%d  closed=%s  quad(indep)=%s  diff=%s" % (h, mp.nstr(closed(h),30), mp.nstr(q1,30), mp.nstr(abs(closed(h)-q1),3)))
exc = (u0 + sum(c[m]/m*u0**m for m in range(2, N+1)))/abs(log(lam))
print("total excess =", mp.nstr(exc, 25))
print("file: 1.17643857242484993361198507419 / 2.53837419022088292804237630168 / 6.88787004399030911240162346160 / -0.4709193856642029910791018")
