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
c=solve(204,{3:1})
for n in (10,20,40,41,42,80,81,120,200):
    if c[n]==0: print(n,"c_n = 0"); continue
    v=mp.mpf(abs(c[n]).numerator)/mp.mpf(abs(c[n]).denominator)
    print("n=%3d |c_n|=%s  |c_n|pi^n n/n! = %s"%(n, mp.nstr(v,6), mp.nstr(v*mp.pi**n*n/mp.factorial(n),12)))
