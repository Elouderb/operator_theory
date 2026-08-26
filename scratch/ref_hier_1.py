import sympy as sp
x,t = sp.symbols('x t')
def P(k, X):
    return sp.binomial(X+k, k+1)
for k in range(0,5):
    Pk = sp.expand(sp.simplify(sp.functions.combinatorial.factorials.rf(x, k+1)*0 + sp.expand(sp.prod([ (x+i) for i in range(0,k+1)])/sp.factorial(k+1))))
    # check binomial closed form equals product form
    diff = sp.simplify(sp.expand(sp.binomial(x+k,k+1).rewrite(sp.gamma)) - Pk)
    # Delta P_k = P_{k-1}(x+1)
    if k>=1:
        Pk1 = sp.expand(sp.prod([ (x+1+i) for i in range(0,k)])/sp.factorial(k))
        d = sp.simplify(sp.expand(Pk.subs(x,x+1)-Pk) - Pk1)
    else:
        d = sp.simplify(sp.expand(Pk.subs(x,x+1)-Pk) - 1)
    # Delta^{k+1} P_k
    e = Pk
    for _ in range(k+1):
        e = sp.expand(e.subs(x,x+1)-e)
    e2 = sp.expand(e.subs(x,x+1)-e)
    # calP_k^{(k+1)}
    calP = sp.expand(Pk.subs(x,x-1))
    dk1 = sp.diff(calP, x, k+1)
    dk2 = sp.diff(calP, x, k+2)
    print(k, "closedform_ok", diff==0, "DeltaP_ok", d==0, "D^{k+1}P=",sp.simplify(e), "D^{k+2}P=",sp.simplify(e2),
          "calP^(k+1)=",sp.simplify(dk1), "calP^(k+2)=",sp.simplify(dk2), "P_k(0)=",sp.simplify(Pk.subs(x,0)))
