import sympy as sp
from math import ceil
def Ek_row(k, N):
    r=[0]*(N+1)
    for m in range(1,k+1):
        if k+m<=N: r[k+m]+= (-1)**m*(k+m)*sp.binomial(k,m)
    return r
ok=True
for N in range(2,31):
    rows=[[0]*(N+1) for _ in range(0)]
    M=[]
    e=[0]*(N+1); e[0]=1; M.append(e)          # c_0 = 0
    for k in range(1, N//2+1): M.append(Ek_row(k,N))
    A=sp.Matrix(M)
    dim=(N+1)-A.rank()
    exp=ceil(N/2)
    ns=A.nullspace()
    # pivot/free structure: which coords can be freely chosen?
    free=set()
    rref,piv=A.rref()
    free={j for j in range(N+1) if j not in piv}
    expected_free={1}|{j for j in range(3,N+1,2)}
    if dim!=exp or free!=expected_free:
        ok=False; print("N=%d dim=%d exp=%d free=%s"%(N,dim,exp,sorted(free)))
print("N=2..30: dim==ceil(N/2) and free vars == {1, odd}:", ok)

# forward solve from c_3=1, all other odd free =0; exact rationals
from fractions import Fraction as Fr
def solve(N, free):
    c=[Fr(0)]*(N+1)
    for j,v in free.items(): c[j]=Fr(v)
    import math
    for k in range(1, N//2+1):
        # E_k: sum_{m=1}^{k} (-1)^m (k+m) C(k,m) c_{k+m} = 0 ; solve for top c_{2k}
        s=sum(Fr((-1)**m*(k+m)*math.comb(k,m))*c[k+m] for m in range(1,k))
        c[2*k]= -s/Fr((-1)**k*2*k)
    return c
c=solve(40,{1:0,3:1})
print("c_2..c_10 (c_3=1):", [str(v) for v in c[2:11]])
# residual check of ALL E_k
import math
res=[sum(Fr((-1)**m*(k+m)*math.comb(k,m))*c[k+m] for m in range(1,k+1)) for k in range(1,21)]
print("all E_k residuals zero (k<=20):", all(r==0 for r in res))
