import sympy as sp
Y,x = sp.symbols('Y x')
def D(expr, funcs):
    # differentiate coefficients only: each f in funcs is Function of x
    return sp.diff(expr, x)
# Case c=0: G = a*Y + b
a=sp.Function('a')(x); b=sp.Function('b')(x); d=sp.Function('d')(x)
def spade(G):
    GD = sp.diff(G, x)          # coefficients only (G has no explicit Y-x mixing beyond coeffs)
    GY = sp.diff(G, Y)
    return sp.simplify(x*(1+Y*(1+Y)*G)*GD - Y*(G-GY))
for name,G in [("c=0: aY+b", a*Y+b), ("c=1: (aY+b)/(Y+d)", (a*Y+b)/(Y+d))]:
    e = spade(G)
    num = sp.simplify(sp.together(e))
    num = sp.numer(sp.cancel(num))
    P = sp.Poly(sp.expand(num), Y)
    print("###", name, " deg:", P.degree())
    for k,c in zip(range(P.degree(),-1,-1), P.all_coeffs()):
        print("  Y^%d:"%k, sp.simplify(c))
