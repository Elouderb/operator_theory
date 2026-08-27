import sympy as sp
x,Y = sp.symbols('x Y')
# Mobius ansatz G = (a*Y+b)/(c*Y+d), coefficients functions of x
a,b,c,d = [sp.Function(n)(x) for n in ('a','b','c','d')]
G = (a*Y+b)/(c*Y+d)
GD = sp.diff(G,x)          # coefficient derivative (Y is independent)
GY = sp.diff(G,Y)
expr = sp.simplify(x*(1+Y*(1+Y)*G)*GD - Y*(G-GY))
num = sp.simplify(sp.numer(sp.together(expr)))
poly = sp.Poly(sp.expand(num), Y)
print("degree in Y:", poly.degree())
eqs=[sp.simplify(co) for co in poly.all_coeffs()]
for i,e in enumerate(eqs): print(i, sp.factor(e))
