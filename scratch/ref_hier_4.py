from mpmath import mp, mpf, zeta, log, diff, binomial, factorial, cos, pi, loggamma, barnesg, mpmathify
import sympy as sp
mp.dps = 30
xs, ts = sp.symbols('x t')
def cpoly(k):
    expr = sp.prod([ (xs-ts+i) for i in range(1,k)])/sp.factorial(k-1) if k>=2 else sp.Integer(1)
    poly = sp.Poly(sp.expand(expr), ts); return [sp.lambdify(xs, poly.coeff_monomial(ts**m),'mpmath') for m in range(k)]
def lam(m,a): return zeta(-m,a,1)-zeta(-m,1,1)
CS={k:cpoly(k) for k in range(1,6)}
def L(k,x):
    if k==0: return log(x)
    return sum(mp.mpf(CS[k][m](x))*lam(m,x+1) for m in range(k))
def P(k,x): return binomial(x+k,k+1)
def G(k,x,q): return (1-q)*P(k,x)+q*L(k,x)
def g(k,x,q): return G(k-1,x,q)                 # inhomogeneity of (K_k)
def f(k,x,q): return G(k,x-1,q)                 # f_k(x)
def D(fn,j,x):
    return sum((-1)**(j-i)*binomial(j,i)*fn(x+i) for i in range(j+1))
q=mpf('0.5'); k=2
print("--- Krull residual Delta f_k - g_k (k=1,2,3; q=0.5) ---")
for kk in [1,2,3]:
    for x in [mpf('0.7'),mpf('2.4'),mpf('5.3')]:
        r=f(kk,x+1,q)-f(kk,x,q)-g(kk,x,q)
        print(f"  k={kk} x={x} resid={mp.nstr(r,5)}  f_k(1)={mp.nstr(f(kk,1,q),5)}")
print("--- deformed Gauss limit at p=k+1, k=2, q=0.5 ---")
def gauss(k,x,q,n):
    p=k+1
    s1=sum(g(k,mpf(i),q) for i in range(1,n))
    s2=sum(g(k,x+i,q) for i in range(0,n))
    s3=sum(binomial(x,j)*D(lambda t: g(k,t,q), j-1, mpf(n)) for j in range(1,p+1))
    return s1-s2+s3
for x in [mpf('0.5'),mpf('1.5'),mpf('2.75')]:
    tgt=f(k,x,q)
    for n in [50,200,800]:
        print(f"  x={x} n={n}  gauss={mp.nstr(gauss(k,x,q,n),15)}  f_k={mp.nstr(tgt,15)} err={mp.nstr(gauss(k,x,q,n)-tgt,4)}")
print("--- Gauss limit with WRONG p=k=2 (should NOT converge to f_k) ---")
def gaussp(k,x,q,n,p):
    s1=sum(g(k,mpf(i),q) for i in range(1,n)); s2=sum(g(k,x+i,q) for i in range(0,n))
    s3=sum(binomial(x,j)*D(lambda t: g(k,t,q), j-1, mpf(n)) for j in range(1,p+1))
    return s1-s2+s3
for x in [mpf('1.5')]:
    for n in [50,200,800]:
        print(f"  p=2 x={x} n={n} val={mp.nstr(gaussp(k,x,q,n,2),12)} f_k={mp.nstr(f(k,x,q),12)}")
