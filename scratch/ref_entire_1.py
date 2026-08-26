# Independent re-derivation of (E_k) straight from (F1), no use of the file's p_n formula.
import sympy as sp

x = sp.symbols('x')
N = 24
c = sp.symbols('c0:%d' % (N+1))

# a,b = roots of z^2 - x z + x  (a+b = ab = x). Verify these ARE the (F1) pair.
d = sp.sqrt(x**2 - 4*x)
a = (x + d)/2
b = (x - d)/2
print("a+b   =", sp.simplify(a+b))
print("a*b   =", sp.simplify(a*b))
print("b - a/(a-1) =", sp.simplify(sp.together(b - a/(a-1))))
print("a^2/(a-1) - x =", sp.simplify(sp.together(a**2/(a-1) - x)))

# p_n = a^n + b^n via Newton/symmetric functions computed from the radicals directly
pn = [sp.simplify(sp.expand(sp.radsimp(sp.expand((a**n + b**n).rewrite(sp.Pow)))))
      for n in range(0, N+1)]
pn = [sp.simplify(sp.expand(sp.nsimplify(sp.expand_func(p)))) for p in pn]
pn = [sp.Poly(sp.expand(sp.simplify(p)), x) for p in pn]
for n in range(0, 7):
    print("p_%d ="%n, pn[n].as_expr())
