from mpmath import mp, mpf, zeta, log, diff, binomial, cos, pi, factorial, nsum, inf
import sympy as sp
mp.dps = 30
xs,ts=sp.symbols('x t')
def cpoly(k):
    e=sp.prod([(xs-ts+i) for i in range(1,k)])/sp.factorial(k-1) if k>=2 else sp.Integer(1)
    P=sp.Poly(sp.expand(e),ts); return [sp.lambdify(xs,P.coeff_monomial(ts**m),'mpmath') for m in range(k)]
def lam(m,a): return zeta(-m,a,1)-zeta(-m,1,1)
CS={k:cpoly(k) for k in range(1,6)}
def L(k,x): return log(x) if k==0 else sum(mp.mpf(CS[k][m](x))*lam(m,x+1) for m in range(k))
def f(k,x,q): return (1-q)*binomial(x-1+k,k+1)+q*L(k,x-1)
def Feps(k,x,q,eps): return f(k,x,q)+eps*(cos(2*pi*x)-1)
q=mpf('0.5')
for k in [1,2,3]:
    epsmax=(1-q)/(2*pi)**(k+1)
    print(f"=== k={k}, q={q}, eps_max={mp.nstr(epsmax,10)} ===")
    for lab,eps in [("endpoint",epsmax),("1.5x",epsmax*mpf('1.5'))]:
        mn=None; arg=None
        xg=[mpf(i)/mpf(40) for i in range(1,801)]   # (0.025, 20]
        for x in xg:
            v=diff(lambda t: Feps(k,t,q,eps), x, k+1)
            if mn is None or v<mn: mn,arg=v,x
        print(f"  {lab}: min_(0,20] F^(k+1) = {mp.nstr(mn,8)} at x={mp.nstr(arg,6)}  -> {'k-convex OK' if mn>0 else 'VIOLATION'}")
    # eventual j-convexity for j<k: F^{(j+1)}
    eps=epsmax
    for j in range(0,k):
        vals=[(x,diff(lambda t: Feps(k,t,q,eps), x, j+1)) for x in [mpf('0.2'),mpf('0.5'),mpf('1'),mpf('2'),mpf('5'),mpf('10'),mpf('20')]]
        neg=[ (mp.nstr(x,4),mp.nstr(v,4)) for x,v in vals if v<=0]
        print(f"  j={j}: F^(j+1) negative at {neg if neg else 'nowhere in sample'}; at x=20: {mp.nstr(vals[-1][1],6)}")
