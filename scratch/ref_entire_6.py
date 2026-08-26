from fractions import Fraction as Fr
import math
def solve(N, free):
    c=[Fr(0)]*(N+1)
    for j,v in free.items(): c[j]=Fr(v)
    for k in range(1, N//2+1):
        s=sum(Fr((-1)**m*(k+m)*math.comb(k,m))*c[k+m] for m in range(1,k))
        c[2*k]=-s/Fr((-1)**k*2*k)
    return c
N=204
for free,name in [({3:1},'c3=1'),({5:1},'c5=1')]:
    c=solve(N,free)
    print("---",name)
    print(" |c_n|^(1/n)/n for n=50,100,200:",
          [round(float(abs(c[n]))**(1.0/n)/n,6) for n in (50,100,200)])
    for n in (40,80,120,160,200):
        r=abs(c[n+2])/abs(c[n]) if c[n]!=0 else None
        if r is None: print("  n=%d c_n=0"%n); continue
        s=math.sqrt(float(r)/((n+1)*(n+2)))
        print("  n=%3d  s_n=%.7f   (1/pi - s_n)*n = %.5f"%(n,s,(1/math.pi-s)*n))
    # direct Gevrey ratio: |c_n| / (n! pi^-n)
    for n in (100,200):
        v=float(abs(c[n]))*math.pi**n/math.exp(math.lgamma(n+1))
        print("  n=%d  |c_n| pi^n / n! = %.6g"%(n,v))
