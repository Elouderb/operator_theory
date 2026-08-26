from mpmath import mp, mpf, zeta, loggamma, log, binomial, barnesg, nsum, inf
import sympy as sp
mp.dps = 40
xs, ts = sp.symbols('x t')

def cpoly(k):
    # Q_k(x,t) = binom(x-t+k-1, k-1) as polynomial in t with coeffs c_{k,m}(x)
    expr = sp.prod([ (xs-ts+i) for i in range(1,k)])/sp.factorial(k-1) if k>=2 else sp.Integer(1)
    poly = sp.Poly(sp.expand(expr), ts)
    return [sp.lambdify(xs, poly.coeff_monomial(ts**m), 'mpmath') for m in range(k)]

def lam(m, a):
    return zeta(-m, a, 1) - zeta(-m, 1, 1)   # zeta'(-m,a) - zeta'(-m)

def L(k, x):
    x = mp.mpf(x)
    if k == 0:
        return log(x)
    cs = cpoly(k)
    return sum(mp.mpf(cs[m](x))*lam(m, x+1) for m in range(k))

# (A) integer check: L_k(n) == sum_{j<=n} L_{k-1}(j)
print("--- integer iterated-sum check ---")
for k in [1,2,3,4]:
    err = max(abs(L(k,n) - sum(L(k-1,j) for j in range(1,n+1))) for n in range(1,8))
    print(f" k={k} max|L_k(n)-sum L_(k-1)(j)| = {mp.nstr(err,5)}  L_k(0)={mp.nstr(L(k,0),5)}")

# (B) Delta L_k(x) = L_{k-1}(x+1) at NON-integer x
print("--- Delta L_k(x) = L_{k-1}(x+1), non-integer x ---")
for k in [1,2,3,4]:
    for x in [mpf('0.5'), mpf('1.7'), mpf('4.3'), mpf('9.75'), mpf('-0.4')]:
        e = L(k,x+1)-L(k,x) - L(k-1,x+1)
        if abs(e) > mpf('1e-30'): print("   FAIL", k, x, mp.nstr(e,5))
    print(f" k={k} ok")

# (C) Lerch-Barnes: lambda_1(x) = (x-1)lnGamma(x) - ln G(x)
print("--- lambda_1 vs (x-1)lnGamma - lnG ---")
for x in [mpf('0.5'), mpf('1.0'), mpf('2.3'), mpf('7.1')]:
    e = lam(1,x) - ((x-1)*loggamma(x) - log(barnesg(x)))
    print("  x=",x," err=", mp.nstr(e,5))

# (D) L_2 = ln G(x+2), ell_2 = ln G(x+1)
print("--- L_2 vs lnG(x+2) ---")
for x in [mpf('0.5'), mpf('2.3'), mpf('6.1')]:
    print("  x=",x," err=", mp.nstr(L(2,x)-log(barnesg(x+2)),5))
