from mpmath import mp, mpf, zeta, log, diff, binomial, cos, pi, factorial
import sympy as sp
mp.dps = 25
xs,ts=sp.symbols('x t')
def cpoly(k):
    e=sp.prod([(xs-ts+i) for i in range(1,k)])/sp.factorial(k-1) if k>=2 else sp.Integer(1)
    P=sp.Poly(sp.expand(e),ts); return [sp.lambdify(xs,P.coeff_monomial(ts**m),'mpmath') for m in range(k)]
def lam(m,a): return zeta(-m,a,1)-zeta(-m,1,1)
CS={k:cpoly(k) for k in range(1,6)}
def L(k,x): return log(x) if k==0 else sum(mp.mpf(CS[k][m](x))*lam(m,x+1) for m in range(k))
def ell(k,x): return L(k,x-1)
print("--- q=1 gap check: does ell_k^{(i)} -> +infty for 1<=i<=k ? ---")
for k in [2,3]:
    for i in range(1,k+1):
        print(f"  k={k} i={i}: ", ", ".join(f"{X}:{mp.nstr(diff(lambda t: ell(k,t),mpf(X),i),6)}" for X in [2,5,20,80,300]))
print("--- Theorem B(6) threshold, k=2, q=0.5, eps=endpoint ---")
q=mpf('0.5'); k=2; eps=(1-q)/(2*pi)**(k+1)
Tthr = 1+mp.sqrt(k*(k+1)*q/(2*eps*(2*pi)**(k+2)))
print("  stated T threshold =", mp.nstr(Tthr,8))
u,X=sp.symbols('u x')
def signser(k,j,x):
    poly=sp.expand(sp.prod([(u-x-i) for i in range(0,k-1)])/sp.factorial(k-1)) if k>=2 else sp.Integer(1)
    P=sp.Poly(poly,u); tot=mp.mpf(0)
    for r in range(P.degree()+1):
        c=P.coeff_monomial(u**r)
        if c==0: continue
        cc=mp.mpf(sp.lambdify(X,c,'mpmath')(x)) if c.free_symbols else mp.mpf(float(c))
        tot+= cc*zeta(j-r,x)
    return (-1)**(k+j+1)*factorial(j-1)*tot
def Fkp2(x): return q*signser(k,k+2,x)+eps*(2*pi)**(k+2)*cos(2*pi*x+(k+2)*pi/2)
for T in [mpf('1.5'),mpf('2'),Tthr,Tthr+1,mpf(10)]:
    vals=[Fkp2(T+mpf(i)/100) for i in range(0,101)]
    print(f"  T={mp.nstr(T,6)}: min={mp.nstr(min(vals),5)} max={mp.nstr(max(vals),5)} sign change={'YES' if min(vals)<0<max(vals) else 'NO'}")
print("  delta_k(T) vs eps(2pi)^{k+2}: ", mp.nstr(-q*signser(k,k+2,Tthr),6), mp.nstr(eps*(2*pi)**(k+2),6))
