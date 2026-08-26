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
c=solve(204,{3:1})
print(" n   |c_n| pi^n / n!      * n")
prev=None
for n in (40,80,120,160,200):
    v=mp.mpf(abs(c[n]).numerator)/mp.mpf(abs(c[n]).denominator)*mp.pi**n/mp.factorial(n)
    print("%4d  %s   %s"%(n, mp.nstr(v,8), mp.nstr(v*n,8)))
# also c5=1 branch, s_n
c5=solve(204,{5:1})
for n in (100,200):
    r=abs(c5[n+2])/abs(c5[n]); s=math.sqrt(float(r)/((n+1)*(n+2)))
    print("c5=1: n=%d s_n=%.7f (1/pi-s_n)n=%.5f"%(n,s,(1/math.pi-s)*n))
