from fractions import Fraction as Fr
import math, mpmath as mp
mp.mp.dps=60
def solve(N, free):
    c=[Fr(0)]*(N+1)
    for j,v in free.items(): c[j]=Fr(v)
    for k in range(1,N//2+1):
        s=sum(Fr((-1)**m*(k+m)*math.comb(k,m))*c[k+m] for m in range(1,k))
        c[2*k]=-s/Fr((-1)**k*2*k)
    return c
def nrm(c,n):
    v=mp.mpf(c[n].numerator)/mp.mpf(c[n].denominator)
    return v*mp.pi**n*n/mp.factorial(n)
N=204
c3=solve(N,{3:1}); c5=solve(N,{5:1})
for n in (100,102,150,200):
    print("n=%d  signed L3=%s  L5=%s"%(n, mp.nstr(nrm(c3,n),12), mp.nstr(nrm(c5,n),12)))
L3=nrm(c3,200); L5=nrm(c5,200); lam=-L3/L5
print("cancelling lambda* = -L3/L5 =", mp.nstr(lam,15))
# exact rational approx of lambda*, then measure growth of the cancelled solution
for q in [Fr(0), Fr(-1), mp.nstr(lam,8)]:
    pass
lr=Fr(int(mp.nstr(lam*10**12,20).split('.')[0]),10**12)
c=solve(N,{3:1,5:lr})
print("with c5=lambda*: |c_n| pi^n n/n! at n=60,100,200:",
      [mp.nstr(abs(nrm(c,n)),8) for n in (60,100,200)])
print("  |c_n|^(1/n)/n at n=100,200:",
      [mp.nstr(mp.power(abs(mp.mpf(c[n].numerator)/mp.mpf(c[n].denominator)),mp.mpf(1)/n)/n,8) for n in (100,200)])
print("  1/(e*pi) =", mp.nstr(1/(mp.e*mp.pi),8))
