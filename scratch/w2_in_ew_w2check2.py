import sympy as sp
x,Y = sp.symbols('x Y')
def coeffs(G):
    GD=sp.diff(G,x); GY=sp.diff(G,Y)
    e=sp.together(x*(1+Y*(1+Y)*G)*GD - Y*(G-GY))
    return [sp.simplify(z) for z in sp.Poly(sp.expand(sp.numer(e)),Y).all_coeffs()]
a,b,d=[sp.Function(n)(x) for n in ('a','b','d')]
print("=== case c=0 (G = a*Y+b) ===")
for i,e in enumerate(coeffs(a*Y+b)): print(i, sp.factor(e))
print("=== case c=1 (G = (a*Y+b)/(Y+d)) ===")
for i,e in enumerate(coeffs((a*Y+b)/(Y+d))): print(i, sp.factor(e))
