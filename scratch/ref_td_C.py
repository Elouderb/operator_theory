from mpmath import mp, mpf, log, exp, lambertw, findroot, diff
mp.dps=45
def alpha(q): return (1-q)/q
def Phi(q,x): return (1-q)*x+q*log(x)
def PhiInv(q,t):
    if q==1: return exp(t)
    a=alpha(q); return (lambertw(exp(t/q)/ (a) *1)*0+ findroot(lambda x: Phi(q,x)-t, exp(t) if t<0 else mpf(1)+t))
def e_q(q):
    if q==1: return mpf(1)
    a=alpha(q); return lambertw(a)/a
def C(q,a): return (alpha(q)*(a-1) if q<1 else 0)+log(a)
def aplus(q): return findroot(lambda a: C(q,a)-1/exp(mpf(1)), mpf('1.2'))
def Lfix(q,a): return exp(-lambertw(-C(q,a)))
def f(q,a,y): return PhiInv(q,y*Phi(q,a))
def finv(q,a,z): return Phi(q,z)/Phi(q,a)
for qs in ['0.25','0.5','0.75','1']:
    q=mpf(qs); print("a_+(%s)="%qs, mp.nstr(aplus(q),12) if q<1 else mp.nstr(exp(1/exp(mpf(1))),12))
