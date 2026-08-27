from fractions import Fraction as F
from math import comb, factorial
def kappa(n,m): return F((-1)**m*(n-1+m)*comb(n-1,m), (n-1)*n)
bad=[]
for n in range(3,201):
    k=n-1
    for m in range(2,n):
        lhs = kappa(n,m)*F(factorial(n), factorial(n-1+m))
        alt = F((-1)**m*comb(k,m)*factorial(k-1), factorial(k+m-1))
        I1  = F((-1)**m*comb(k,m)*factorial(k-1), factorial(k+m))   # candidate (I1)
        if lhs!=alt: bad.append(('alt',n,m))
        if lhs!=I1*(k+m): bad.append(('I1x',n,m))
print("mismatches:",bad[:5],len(bad))
