from fractions import Fraction as Fr
import math, mpmath as mp
mp.mp.dps=100
def solve(N, free):
    c=[Fr(0)]*(N+1)
    for j,v in free.items(): c[j]=Fr(v)
    for k in range(1,N//2+1):
        s=sum(Fr((-1)**m*(k+m)*math.comb(k,m))*c[k+m] for m in range(1,k))
        c[2*k]=-s/Fr((-1)**k*2*k)
    return c
N=204
B={j:solve(N,{j:1}) for j in (3,5,7,9)}
def combo(coef):
    return [sum(coef.get(j,Fr(0))*B[j][n] for j in B) for n in range(N+1)]
def nrm(c,n):
    if c[n]==0: return mp.mpf(0)
    return (mp.mpf(c[n].numerator)/mp.mpf(c[n].denominator))*mp.pi**n*n/mp.factorial(n)
import itertools
def kill(js, targets):
    # solve for coefficients of B[js[1:]] given B[js[0]]=1 so that c_t=0 for t in targets
    import sympy as sp
    A=sp.Matrix([[sp.Rational(B[j][t]) for j in js[1:]] for t in targets])
    b=sp.Matrix([-sp.Rational(B[js[0]][t]) for t in targets])
    x=A.solve(b)
    co={js[0]:Fr(1)}
    for j,v in zip(js[1:],x): co[j]=Fr(int(sp.numer(v)),int(sp.denom(v)))
    return co
for js,tg,name in [((3,5),(200,),'1 param killed'),((3,5,7),(198,200),'2 killed'),((3,5,7,9),(196,198,200),'3 killed')]:
    co=kill(list(js),list(tg)); c=combo(co)
    vals=[(n,float(mp.log10(abs(nrm(c,n))))) for n in (60,100,140,180) ]
    sl=(vals[-1][1]-vals[0][1])/(180-60)
    print("%s  free=%s"%(name,{k:mp.nstr(mp.mpf(v.numerator)/mp.mpf(v.denominator),8) for k,v in co.items()}))
    print("   log10|c_n|pi^n n/n! at n=60,100,140,180:", [round(v,2) for _,v in vals],
          " slope/step=%.4f -> effective Borel radius ~ %.3f*pi"%(sl, 1.0/(10**sl)))
