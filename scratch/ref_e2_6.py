import mpmath as mp
from math import comb, factorial
mp.mp.dps=30
def Rn(n,rho):
    k=n-1; s=mp.mpf(0)
    for m in range(2,n):
        s += mp.mpf(comb(k,m))*mp.factorial(k-1)/mp.factorial(k+m-1)*mp.mpf(rho)**(m-1)
    return s
g=lambda u:(mp.e**u-1-u)/u
tau=mp.findroot(lambda t: mp.e**t-1-2*t,1.25)
for rho in [1.3,2,2*mp.pi,tau]:
    n0=None; prev=-1; inc=True
    for n in range(3,400):
        r=Rn(n,rho)
        if r<prev-mp.mpf('1e-25'): inc=False
        prev=r
        if n0 is None and r>=1: n0=n
    print("rho=%-10s g=%-12s n0=%s  R_400 approx %s  increasing=%s"%(
        mp.nstr(rho,8), mp.nstr(g(rho),8), n0, mp.nstr(Rn(399,rho),10), inc))
print("R_n(tau*) at n=50,200,399:", [mp.nstr(Rn(n,tau),12) for n in (50,200,399)])
