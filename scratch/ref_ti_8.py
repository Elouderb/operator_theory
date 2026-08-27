from mpmath import mp, mpf, log, exp, findroot, diff
mp.dps = 30
u = lambda x: log(x)*(exp(x*log(x))-1)
xs = findroot(lambda x: diff(u,x), mpf('0.2'))
print("||u||_inf =", mp.nstr(u(xs),12), " at x =", mp.nstr(xs,8), " file 0.4763332870...")
# ubar bound used for absolute convergence
ub = lambda x: (-log(x))*(exp(x*(-log(x)))-1)
xs2 = findroot(lambda x: diff(ub,x), mpf('0.2'))
print("||ubar||_inf =", mp.nstr(ub(xs2),12), "  (must be finite)")
# Lemma 2.4 constants: C1=1, C_{n+1}=C_n e^{C_n/e} (odd->even), C_{n+1}=? check sup|w_n|
def t(x,n):
    y=x
    for _ in range(n-1): y=exp(y*log(x))
    return y
for n in [2,3,4,5]:
    w = (lambda x,n=n: t(x,n-1)*log(x)) if n%2==0 else (lambda x,n=n: (t(x,n-1)-1)*log(x))
    m = max(abs(w(mpf(i)/2000)) for i in range(1,2001))
    print("sup|w_%d| ~ %s" % (n, mp.nstr(m,8)))
