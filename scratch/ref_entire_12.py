from fractions import Fraction as Fr
import math, mpmath as mp
mp.mp.dps=80
def solve(N, free):
    c=[Fr(0)]*(N+1)
    for j,v in free.items(): c[j]=Fr(v)
    for k in range(1,N//2+1):
        s=sum(Fr((-1)**m*(k+m)*math.comb(k,m))*c[k+m] for m in range(1,k))
        c[2*k]=-s/Fr((-1)**k*2*k)
    return c
def nrm(c,n):
    if c[n]==0: return mp.mpf(0)
    return (mp.mpf(c[n].numerator)/mp.mpf(c[n].denominator))*mp.pi**n*n/mp.factorial(n)
N=204
c3=solve(N,{3:1}); c5=solve(N,{5:1})
lam=-c3[200]/c5[200]                       # EXACT rational: kills c_200 exactly
print("lambda* exact ~", mp.nstr(mp.mpf(lam.numerator)/mp.mpf(lam.denominator),25))
c=solve(N,{3:1,5:lam})
print("c_200 =",c[200])
for n in (60,100,140,180,190,196,202,204):
    print("  n=%3d  |c_n| pi^n n/n! = %s"%(n, mp.nstr(abs(nrm(c,n)),10)))
