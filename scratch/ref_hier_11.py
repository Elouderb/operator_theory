from mpmath import mp, mpf, zeta, log, binomial, exp, lambertw, findroot, factorial
import sympy as sp
mp.dps=25
xs,ts=sp.symbols('x t')
def cpoly(k):
    e=sp.prod([(xs-ts+i) for i in range(1,k)])/sp.factorial(k-1) if k>=2 else sp.Integer(1)
    P=sp.Poly(sp.expand(e),ts); return [sp.lambdify(xs,P.coeff_monomial(ts**m),'mpmath') for m in range(k)]
def lam(m,a): return zeta(-m,a,1)-zeta(-m,1,1)
CS={k:cpoly(k) for k in range(1,6)}
def L(k,x): return log(x) if k==0 else sum(mp.mpf(CS[k][m](x))*lam(m,x+1) for m in range(k))
def Phiinv(s,q):
    al=(1-q)/q; return (lambertw(al*exp(s/q))/al).real
def Fk(k,x,q): return Phiinv((1-q)*binomial(x+k,k+1)+q*L(k,x),q)
print("--- Table 6.3 (k=2) ---")
for n in range(1,6):
    row=[mp.nstr(Fk(2,mpf(n),q),10) for q in [mpf('0.25'),mpf('0.5'),mpf('0.9')]]
    print(f"  n={n} P2={binomial(n+2,3)} {row} e^L2={mp.nstr(exp(L(2,mpf(n))),8)}")
print("--- invariant points x_k*: root of L_k = ln P_k ---")
for k in [1,2,3,4]:
    r=findroot(lambda x: L(k,x)-log(binomial(x+k,k+1)), mpf('2.9') if k>1 else mpf('3.1'))
    print(f"  k={k}: x_k* = {mp.nstr(r,18)}")
print("--- fold identity check: F^[k]_q(n) = A_q-fold of F^[k-1]_q(1..n) ---")
def Phi(x,q): return (1-q)*x+q*log(x)
for k in [2,3]:
    for q in [mpf('0.25'),mpf('0.9')]:
        err=max(abs(Phi(Fk(k,mpf(n),q),q)-sum(Phi(Fk(k-1,mpf(j),q),q) for j in range(1,n+1))) for n in range(1,8))
        print(f"  k={k} q={q} max err = {mp.nstr(err,5)}")
