import sympy as sp
x,Y=sp.symbols('x Y'); A,MU=sp.symbols('A mu')
d=sp.Function('d')(x); dp=sp.Derivative(d,x)
G=(A*Y+MU*d)/(Y+d)
GD=sp.diff(G,x); GY=sp.diff(G,Y)
e=sp.together(x*(1+Y*(1+Y)*G)*GD - Y*(G-GY))
co=[sp.factor(sp.simplify(z)) for z in sp.Poly(sp.expand(sp.numer(e)),Y).all_coeffs()]
print("num degree:",len(co)-1)
for i,z in enumerate(co): print("Y^%d:"%(len(co)-1-i), z)
s=sp.solve(co[0],dp,dict=True); print("solve top:",s)
if s:
    v=s[0][dp]
    for i in (1,2,3):
        if i<len(co): print("next",i,"=>",sp.factor(sp.simplify(co[i].subs(dp,v))))
