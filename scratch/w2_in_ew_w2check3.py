import sympy as sp
x,Y=sp.symbols('x Y'); L=sp.Function
def sysof(G):
    GD=sp.diff(G,x); GY=sp.diff(G,Y)
    e=sp.together(x*(1+Y*(1+Y)*G)*GD - Y*(G-GY))
    return [sp.simplify(z) for z in sp.Poly(sp.expand(sp.numer(e)),Y).all_coeffs()]
b=sp.Function('b')(x); d=sp.Function('d')(x)
A,MU,LAM=sp.symbols('A mu lam', constant=True)   # constants
print("A) c=0, G=A*Y+B with A,B const-or-not: eq0 => a a'=0, eq4 => b'=0")
print("  A1 a=0,b const:", [sp.simplify(z) for z in sysof(sp.Symbol('B'))])
print("  A2 a=A const, b=B const:", [sp.simplify(z) for z in sysof(sp.Symbol('A')*Y+sp.Symbol('B'))])
print("B) c=1,a=0,d=0 : G=b/Y, b'=1/x")
r=[sp.simplify(z.subs(sp.Derivative(b,x),1/x)) for z in sysof(b/Y)]; print("  ",r)
print("C) c=1,a=0,d=lam*b, b'=1/x : G=b/(Y+lam*b)")
r=[sp.simplify(sp.expand(z.subs(sp.Derivative(b,x),1/x))) for z in sysof(b/(Y+LAM*b))]; print("  ",r)
print("D) c=1,a=A const,d!=0,b=mu*d : G=(A*Y+mu*d)/(Y+d)")
r=[sp.simplify(sp.expand(z)) for z in sysof((A*Y+MU*d)/(Y+d))]
sol=sp.solve([r[1]],[sp.Derivative(d,x)],dict=True); print("  eq1 =>",sol)
if sol:
    dp=sol[0][sp.Derivative(d,x)]
    print("  eq2 after subst:", sp.simplify(sp.expand(r[2].subs(sp.Derivative(d,x),dp))))
