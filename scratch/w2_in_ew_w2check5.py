import sympy as sp
x,Y=sp.symbols('x Y'); A=sp.Symbol('A'); b=sp.Function('b')(x)
G=(A*Y+b)/Y
e=sp.together(x*(1+Y*(1+Y)*G)*sp.diff(G,x) - Y*(G-sp.diff(G,Y)))
co=[sp.factor(sp.simplify(z)) for z in sp.Poly(sp.expand(sp.numer(e)),Y).all_coeffs()]
for i,z in enumerate(co): print("Y^%d:"%(len(co)-1-i), z)
