from fractions import Fraction as Fr
import math
bad=[]
for k in range(1,200):
    for m in range(1,k+1):
        lhs=Fr(math.comb(k,m)*math.factorial(k), math.factorial(k+m))
        prod=Fr(1)
        for i in range(m): prod*=Fr(k-i,k+1+i)
        if lhs != prod/math.factorial(m): bad.append(('id',k,m))
        if not (lhs < Fr(1,math.factorial(m))): bad.append(('I1',k,m))
print("(I1) identity + STRICT bound exact, 1<=m<=k<=199:", "OK" if not bad else bad[:5])
for (k,t) in [(12,1.1),(50,1.1),(323,1.25),(1000,1.25),(11,1.1),(322,1.25)]:
    fin=sum((1+m/k)*t**(m-1)/math.factorial(m) for m in range(2,k+1))
    inf=(math.exp(t)-1-t)/t+(math.exp(t)-1)/k
    print("k=%4d tau=%.2f finite=%.10f theta_k=%.10f theta<1:%s"%(k,t,fin,inf,inf<1))
