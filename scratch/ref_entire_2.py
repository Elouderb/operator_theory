import sympy as sp
x = sp.symbols('x')
N = 40
# p_n from the radical roots (independent of the file's closed form)
d = sp.sqrt(x**2-4*x); a=(x+d)/2; b=(x-d)/2
p=[sp.Integer(2), x]
for n in range(2,N+1): p.append(sp.expand(x*(p[-1]-p[-2])))
# sanity: recursion vs radicals for n<=8
for n in range(0,9):
    assert sp.simplify(sp.expand(sp.radsimp(a**n+b**n)) - p[n])==0, n
print("p_n recursion == a^n+b^n for n<=8: OK")

c = sp.symbols('c0:%d'%(N+1))
q = [sp.expand(p[n]-x**n) for n in range(N+1)]
F = sp.Poly(sp.expand(sum(c[n]*q[n] for n in range(N+1))), x)
print("k=0 eq:", F.coeff_monomial(1))
bad=[]
for k in range(1, N//2+1):
    mine = sp.expand(F.coeff_monomial(x**k))
    theirs = sp.expand(sum((-1)**m*(k+m)*sp.binomial(k,m)*c[k+m] for m in range(1,k+1)))
    # file's (E_k) is up to a positive factor 1/k of the x^k coefficient? check ratio
    if sp.simplify(mine*k - theirs)!=0:
        bad.append((k, mine, theirs))
print("k*[x^k] == file's E_k for k=1..%d:"%(N//2), "OK" if not bad else bad[:3])
for k in range(1,5):
    print("  [x^%d]:"%k, sp.expand(F.coeff_monomial(x**k)))
