from mpmath import mp, mpf, zeta, log, diff, binomial, cos, pi, factorial, psi, barnesg, findroot, exp, lambertw
import sympy as sp
mp.dps = 25
xs,ts=sp.symbols('x t')
def cpoly(k):
    e=sp.prod([(xs-ts+i) for i in range(1,k)])/sp.factorial(k-1) if k>=2 else sp.Integer(1)
    P=sp.Poly(sp.expand(e),ts); return [sp.lambdify(xs,P.coeff_monomial(ts**m),'mpmath') for m in range(k)]
def lam(m,a): return zeta(-m,a,1)-zeta(-m,1,1)
CS={k:cpoly(k) for k in range(1,6)}
def L(k,x): return log(x) if k==0 else sum(mp.mpf(CS[k][m](x))*lam(m,x+1) for m in range(k))
q=mpf('0.5'); k=2; eps=(1-q)/(2*pi)**(k+1)
def Feps(x): return (1-q)*binomial(x-1+k,k+1)+q*L(k,x-1)+eps*(cos(2*pi*x)-1)
print("--- k=2, eps=endpoint: lower-order derivatives (eventual j-convexity, j=0,1) ---")
for j in [0,1]:
    print(f"  F^({j+1}):", ", ".join(f"{mp.nstr(x,3)}:{mp.nstr(diff(Feps,x,j+1),5)}" for x in
        [mpf('0.1'),mpf('0.3'),mpf('0.6'),mpf('1'),mpf('1.5'),mpf('2'),mpf('3'),mpf('6'),mpf('12')]))
print("--- Prop 6.2: phi_2 = L_2 - ln P_2, convexity + roots ---")
def phi2(x): return L(2,x)-log(binomial(x+2,3))
def phi2pp(x): return psi(0,x+1)+(x+1)*psi(1,x+1)-1+1/x**2+1/(x+1)**2+1/(x+2)**2
mn=min(((mpf(i)/200, phi2pp(mpf(i)/200)) for i in range(1,4001)), key=lambda p:p[1])
print("  min phi_2'' on (0.005,20] =", mp.nstr(mn[1],8), "at x=", mp.nstr(mn[0],5))
print("  phi_2''(0.001)=", mp.nstr(phi2pp(mpf('0.001')),6), " phi_2''(100)=", mp.nstr(phi2pp(mpf(100)),6))
print("  phi_2(1)=",mp.nstr(phi2(1),5)," phi_2(2)=",mp.nstr(phi2(2),5)," phi_2(3)=",mp.nstr(phi2(3),5))
r=findroot(phi2, mpf('2.88')); print("  x_2* =", mp.nstr(r,20))
print("  claimed 2.88364808456867103")
# closed-form check of L_2'' vs numeric
for x in [mpf('0.7'),mpf('3.2')]:
    print("  L_2''(x) closed vs numeric:", mp.nstr(psi(0,x+1)+(x+1)*psi(1,x+1)-1,12), mp.nstr(diff(lambda t:L(2,t),x,2),12))
# invariant value F^{[2]}_q(x_2*) for several q
def Phiinv(s,q):
    al=(1-q)/q; return lambertw(al*exp(s/q))/al
for qq in [mpf('0.25'),mpf('0.5'),mpf('0.9')]:
    G=(1-qq)*binomial(r+2,3)+qq*L(2,r)
    print("  q=",qq," F^[2]_q(x2*)=", mp.nstr(Phiinv(G,qq).real,16))
print("  claimed 9.11538967469307")
