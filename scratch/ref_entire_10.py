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
for free in ({3:1},{5:1},{3:1,5:-1},{7:1}):
    c=solve(204,free); row=[]
    for n in (60,100,140,200):
        v=mp.mpf(abs(c[n]).numerator)/mp.mpf(abs(c[n]).denominator)
        row.append(mp.nstr(v*mp.pi**n*n/mp.factorial(n),12))
    print(free, "-> |c_n| pi^n n/n! at n=60,100,140,200:", row)
