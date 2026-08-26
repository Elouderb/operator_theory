"""Independent numerical checks of the boxed formulas in the checkpoint."""
from mpmath import mp, mpf, lambertw, log, exp, findroot, e as E, diff, nstr, taylor
mp.dps = 30

def Phi(q, x):  return (1-q)*x + q*log(x)
def alpha(q):   return (1-q)/q
def PhiInv(q, s):
    a = alpha(q); return lambertw(a*exp(s/q))/a
def A(q,a,b):   return PhiInv(q, Phi(q,a)+Phi(q,b))
def M(q,a,b):   return PhiInv(q, b*Phi(q,a))
def A_cf(q,a,b):
    al=alpha(q); return lambertw(al*a*b*exp(al*(a+b)))/al
def M_cf(q,a,b):
    al=alpha(q); return lambertw(al*a**b*exp(al*a*b))/al

ok = lambda name, x, y, tol=1e-12: print(f"{'OK ' if abs(x-y)<tol else 'BAD'} {name}: {nstr(x,15)} vs {nstr(y,15)}")

print("== closed forms / inverse ==")
for q in [mpf('0.25'), mpf('0.5'), mpf('0.8')]:
    ok(f"PhiInv o Phi q={q}", PhiInv(q, Phi(q, mpf(3))), mpf(3))
    ok(f"A closed form q={q}", A(q,2,mpf(3.7)), A_cf(q,2,mpf(3.7)))
    ok(f"M closed form q={q}", M(q,mpf(2.5),mpf(1.7)), M_cf(q,mpf(2.5),mpf(1.7)))
    ok(f"recursion M(a,b+1)=A(a,M(a,b)) q={q}", M(q,mpf(2.5),mpf(2.7)), A(q,mpf(2.5),M(q,mpf(2.5),mpf(1.7))))
    ok(f"assoc A q={q}", A(q,A(q,2,3),5), A(q,2,A(q,3,5)))
    ok(f"2[r]2=4 first strip q={q}", A(q,2,2), mpf(4))
    ok(f"2[r]2=4 second strip q={q}", M(q,2,2), mpf(4))
    ok(f"locus (a-1)(b-1)=1: A(3,1.5)=4.5 q={q}", A(q,3,mpf(1.5)), mpf(4.5))
    ok(f"2nd-strip locus ab=a^b: M(4^(1/3),4)=4*4^(1/3) q={q}", M(q,mpf(4)**(mpf(1)/3),4), 4*mpf(4)**(mpf(1)/3))
    eq = lambertw(alpha(q))/alpha(q)
    ok(f"neutral e_q q={q}", A(q, mpf(3), eq), mpf(3))
    # rank inverse, first strip
    a,b = mpf(3), mpf(5); n = A(q,a,b)
    ok(f"rank inverse strip1 q={q}", (a+b-n)/(a+b-n+log(n/(a*b))), q)
    n = M(q,a,b)
    ok(f"rank inverse strip2 q={q}", (a*b-n)/(a*b-n+log(n/a**b)), q)
print("midpoint identity Omega:", nstr(lambertw(1),12))

print("\n== endpoint limits ==")
for q in [mpf('0.999'), mpf('0.9999')]:
    print(f" q={q}: A->ab? A(3,5)={nstr(A(q,3,5),10)} (15);  M->a^b? M(3,2.5)={nstr(M(q,3,mpf(2.5)),10)} ({nstr(mpf(3)**2.5,10)})")
for q in [mpf('0.001'), mpf('0.0001')]:
    print(f" q={q}: A->a+b? A(3,5)={nstr(A(q,3,5),10)} (8);  M->ab? M(3,2.5)={nstr(M(q,3,mpf(2.5)),10)} (7.5)")

print("\n== monotonicity of A_q(a,b) in q (is the 'in-between' operation actually between?) ==")
for (a,b) in [(3,5),(1.2,1.3),(0.5,0.5),(10,0.1)]:
    vals=[A(mpf(q),mpf(a),mpf(b)) for q in [0.001,0.2,0.4,0.6,0.8,0.999]]
    print(f" (a,b)=({a},{b}): a+b={a+b}, ab={a*b}:", [nstr(v,6) for v in vals])

print("\n== fixed points / multiplier / thresholds ==")
def f(q,a,y): return M(q,a,y)
def C(q,a):  return alpha(q)*(a-1)+log(a)
def lam(q,L): return ((1-q)*L+q*log(L))/((1-q)*L+q)
def a_plus(q):
    al=alpha(q); return lambertw(al*exp(al+1/E))/al
def L_minus(q):
    al=alpha(q); return lambertw(2*al/E)/(2*al)
def a_minus(q):
    al=alpha(q); Lm=L_minus(q); return lambertw(al*exp(al+log(Lm)/Lm))/al
for q in [mpf('0.3'), mpf('0.7'), mpf('0.99'), mpf('0.9999')]:
    ap, am = a_plus(q), a_minus(q)
    # at a_plus, fixed point should be L=e with multiplier 1
    ok(f"a+(q) gives fixed pt at e   q={q}", f(q,ap,E), E)
    ok(f"multiplier at a+ is 1       q={q}", lam(q,E), mpf(1), 1e-18)
    Lm = L_minus(q)
    ok(f"a-(q): L- is fixed point    q={q}", f(q,am,Lm), Lm, 1e-18)
    ok(f"multiplier at a- is -1      q={q}", lam(q,Lm), mpf(-1), 1e-18)
    # numeric multiplier vs formula
    ok(f"f'(L) numeric vs formula    q={q}", diff(lambda y: f(q,am,y), Lm), lam(q,Lm), 1e-15)
    print(f"   a+({q})={nstr(ap,12)}  a-({q})={nstr(am,12)}   [targets e^(1/e)={nstr(E**(1/E),10)}, e^-e={nstr(E**(-E),10)}]")

print("\n== does a 2-cycle actually appear just below a_-(q)?  (q=0.7) ==")
q=mpf('0.7'); am=a_minus(q)
for a in [am*mpf('1.02'), am*mpf('0.98')]:
    y=mpf('0.9')
    for _ in range(4000): y=f(q,a,y)
    orbit=[f(q,a,y)]
    for _ in range(3): orbit.append(f(q,a,orbit[-1]))
    print(f"  a={nstr(a,8)} ({'above' if a>am else 'below'} a-): late orbit", [nstr(v,8) for v in orbit])

print("\n== Schroeder coefficients c2, c3 ==")
q=mpf("0.6"); a=mpf("1.15"); print("  a+(0.6)=",nstr(a_plus(q),8))
L = findroot(lambda y: f(q,a,y)-y, mpf(2))
lm = lam(q,L)
ts = taylor(lambda x: f(q,a,L+x)-L, 0, 3)   # f(L+x)-L = lm x + f2 x^2 + f3 x^3
f2,f3 = ts[2],ts[3]
c2 = f2/(lm*(1-lm)); c3=(f3+2*lm*f2*c2)/(lm*(1-lm**2))
c2_doc = lm/(2*L*(1-log(L)))
c3_doc = lm**2*(1+2*log(L))/(6*L**2*(1-log(L))**2*(1+lm))
print(f"  L={nstr(L,10)} lambda={nstr(lm,10)}")
ok("c2 doc formula", c2, c2_doc, 1e-15)
ok("c3 doc formula", c3, c3_doc, 1e-15)

print("\n== deformed factorial ==")
from mpmath import factorial
for q in [mpf('0.5'), mpf('0.3')]:
    al=alpha(q)
    fold = mpf(1)
    for k in range(2,6): fold = A(q, fold, mpf(k))
    cf = lambertw(al*factorial(5)*exp(al*5*6/2))/al
    ok(f"F_q(5) fold vs closed form q={q}", fold, cf, 1e-18)
    ok(f"F_q(3)=6 invariant q={q}", lambertw(al*factorial(3)*exp(al*3*4/2))/al, mpf(6))
