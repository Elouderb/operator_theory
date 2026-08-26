from mpmath import mp, mpf, zeta, log, diff, binomial, cos, pi, factorial, nsum, inf
import sympy as sp
mp.dps = 25
xs,ts=sp.symbols('x t')
def cpoly(k):
    e=sp.prod([(xs-ts+i) for i in range(1,k)])/sp.factorial(k-1) if k>=2 else sp.Integer(1)
    P=sp.Poly(sp.expand(e),ts); return [sp.lambdify(xs,P.coeff_monomial(ts**m),'mpmath') for m in range(k)]
def lam(m,a): return zeta(-m,a,1)-zeta(-m,1,1)
CS={k:cpoly(k) for k in range(1,6)}
def L(k,x): return log(x) if k==0 else sum(mp.mpf(CS[k][m](x))*lam(m,x+1) for m in range(k))
def ellD(k,j,x):   # Sign Lemma series, valid j>=k+1
    return (-1)**(k+j+1)*factorial(j-1)*nsum(lambda N: binomial(N,k-1)*(x+N)**(-mpf(j)),[0,inf])
def calPD(k,i,x):  # d^i/dx^i binom(x+k-1,k+1)
    e=sp.prod([(xs-1+m) for m in range(0,k+1)])/sp.factorial(k+1)
    return mp.mpf(sp.lambdify(xs,sp.diff(sp.expand(e),xs,i),'mpmath')(x))
def Ftop(k,x,q,eps):  # F^{(k+1)}
    return (1-q)*1 + q*ellD(k,k+1,x) + eps*(2*pi)**(k+1)*cos(2*pi*x+(k+1)*pi/2)
q=mpf('0.5')
for k in [1,2,3]:
    em=(1-q)/(2*pi)**(k+1)
    for lab,eps in [("endpoint",em),("1.5x",em*mpf('1.5')),("2x",em*2)]:
        vals=[(mpf(i)/40,Ftop(k,mpf(i)/40,q,eps)) for i in range(1,801)]
        mn=min(vals,key=lambda p:p[1])
        print(f"k={k} eps={lab:8s} min_(0.025,20] F^(k+1) = {mp.nstr(mn[1],8)} at x={mp.nstr(mn[0],5)}  {'OK' if mn[1]>0 else 'VIOLATION'}")
    print(f"   large-x: F^(k+1)(1000)={mp.nstr(Ftop(k,mpf(1000),q,em),8)}, F^(k+1)(1000.25)={mp.nstr(Ftop(k,mpf('1000.25'),q,em),8)}")
print("--- k=2: lower-order derivatives at the endpoint eps ---")
k=2; eps=(1-q)/(2*pi)**(k+1)
def Feps(x): return (1-q)*binomial(x-1+k,k+1)+q*L(k,x-1)+eps*(cos(2*pi*x)-1)
for j in [0,1]:
    row=[]
    for x in [mpf('0.1'),mpf('0.25'),mpf('0.5'),mpf('1'),mpf('2'),mpf('5'),mpf('10')]:
        row.append((x,diff(Feps,x,j+1)))
    print(f"  F^({j+1}) :", ", ".join(f"{mp.nstr(x,3)}:{mp.nstr(v,5)}" for x,v in row))
