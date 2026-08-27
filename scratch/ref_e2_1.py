from fractions import Fraction as F
from math import comb, factorial
import mpmath as mp
mp.mp.dps=40

def kappa(n,m):  # (1.1)
    return F((-1)**m*(n-1+m)*comb(n-1,m), (n-1)*n)

# ---- Prop 1.1 exact identity ----
bad=[]
for n in range(3,201):
    k=n-1
    for m in range(2,n):
        lhs = kappa(n,m)*F(factorial(n), factorial(n-1+m))
        prod = F(1)
        for i in range(m): prod *= F(k-i, k+1+i)
        rhs = F((-1)**m, factorial(m))*F(k+m,k)*prod
        alt = F((-1)**m*comb(k,m)*factorial(k-1), factorial(k+m-1))  # proof's (I1) claim
        if lhs!=rhs: bad.append(('boxed',n,m))
        if lhs!=alt*F(k+m,k)/F(k+m,k): pass
        if alt*1 != lhs/F(k+m,k)*1: bad.append(('I1',n,m))
print("Prop1.1 identity mismatches:", bad[:5], "count", len(bad))

# ---- symbol constants ----
lam = lambda s: (mp.e**(-s)-1+s)/s
g   = lambda u: (mp.e**u-1-u)/u
tau = mp.findroot(lambda t: mp.e**t-1-2*t, 1.25)
print("tau* =", mp.nstr(tau,18), " g(tau*)=", mp.nstr(g(tau),10))
print("g(2pi) =", mp.nstr(g(2*mp.pi),10))
th=mp.findroot(lambda t: t*mp.sin(t)+mp.cos(t)-1, 2.3)
print("theta_1 =", mp.nstr(th,18), " |lam(i th)|=", mp.nstr(abs(lam(1j*th)),12))
# |lam(i th)|^2 formula
for t in [0.5,1.0,2.33112237041442,4.0,6.0]:
    T=mp.mpf(t); f1=abs(lam(1j*T))**2; f2=1-2*mp.sin(T)/T+(2-2*mp.cos(T))/T**2
    print("  th=%s  |lam|^2=%s  formula=%s"%(t,mp.nstr(f1,12),mp.nstr(f2,12)))
print("|lam(2pi i)| =", mp.nstr(abs(lam(2j*mp.pi)),12), " lam(2pi i)=",mp.nstr(lam(2j*mp.pi),12))
print("|lam(-u)| vs g(u) at u=3:", mp.nstr(abs(lam(-mp.mpf(3))),12), mp.nstr(g(mp.mpf(3)),12))
