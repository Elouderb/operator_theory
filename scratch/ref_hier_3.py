from mpmath import mp, mpf, zeta, log, diff, binomial, factorial, nsum, inf
import sympy as sp
mp.dps = 30
xs, ts = sp.symbols('x t')
def cpoly(k):
    expr = sp.prod([ (xs-ts+i) for i in range(1,k)])/sp.factorial(k-1) if k>=2 else sp.Integer(1)
    poly = sp.Poly(sp.expand(expr), ts)
    return [sp.lambdify(xs, poly.coeff_monomial(ts**m), 'mpmath') for m in range(k)]
def lam(m, a): return zeta(-m, a, 1) - zeta(-m, 1, 1)
CS = {k: cpoly(k) for k in range(1,5)}
def L(k, x):
    if k == 0: return log(x)
    return sum(mp.mpf(CS[k][m](x))*lam(m, x+1) for m in range(k))
def ell(k, x): return L(k, x-1)          # unit shift
def series(k, j, x):
    return (-1)**(k+j+1)*factorial(j-1)*nsum(lambda N: binomial(N,k-1)*(x+N)**(-mpf(j)), [0, inf])
print("--- Sign Lemma: ell_k^{(j)} vs series ---")
for k in [1,2,3]:
    for j in [k+1,k+2,k+3]:
        for x in [mpf('0.5'), mpf('2'), mpf('10')]:
            num = diff(lambda t: ell(k,t), x, j)
            ser = series(k,j,x)
            rel = abs(num-ser)/max(abs(ser),mpf(1))
            flag = "OK " if rel < mpf('1e-14') else "FAIL"
            print(f"  {flag} k={k} j={j} x={x}  num={mp.nstr(num,12)} ser={mp.nstr(ser,12)} rel={mp.nstr(rel,3)} sign_pred={(-1)**(k+j+1)}")
print("--- ell_k^{(k+1)} > 0 on (0,inf)? scan ---")
for k in [1,2,3,4]:
    vals=[]
    for x in [mpf('0.001'),mpf('0.01'),mpf('0.1'),mpf('0.5'),mpf('1'),mpf('2'),mpf('5'),mpf('20'),mpf('100')]:
        vals.append((x, diff(lambda t: ell(k,t), x, k+1)))
    print(f"  k={k} min over scan = {mp.nstr(min(v for _,v in vals),8)}  at x={min(vals,key=lambda p:p[1])[0]}")
    print(f"        x*ell^(k+1) at x=100: {mp.nstr(100*vals[-1][1],8)} (should ->1)")
