from mpmath import mp, mpf, findroot, log, exp, lambertw, diff
mp.dps = 40
def Phi(q,y): return (1-q)*y + q*log(y)
def Mq(q,x):
    r = findroot(lambda m: Phi(q,m) - x*Phi(q,x), mpf(x)**2 + mpf('1e-3'))
    return r
print("Prop 1.14  alpha*M_q(x,x) vs W(alpha x^x e^{alpha x^2}):")
for q in [mpf('0.2'), mpf('0.5'), mpf('0.9')]:
    al = (1-q)/q
    for x in [mpf('0.3'), mpf('1.7'), mpf(3)]:
        m = Mq(q,x); w = lambertw(al*exp(x*log(x))*exp(al*x*x)).real
        print("  q=%s x=%s  a*m=%s  W=%s  diff=%s" % (mp.nstr(q,2),mp.nstr(x,2),mp.nstr(al*m,25),mp.nstr(w,25),mp.nstr(abs(al*m-w),3)))
print("Thm 2.6  dM/dq numeric vs both boxed forms:")
for x in [mpf('0.2'),mpf('0.5'),mpf('0.9'),mpf('1.5'),mpf(3)]:
    for q in [mpf('0.3'), mpf('0.7')]:
        m = Mq(q,x); num = diff(lambda qq: Mq(qq,x), q)
        Pp = (1-q) + q/m
        f1 = (m - x**2)/(q*Pp); f2 = (x*log(x) - log(m))/((1-q)*Pp)
        print("  x=%s q=%s num=%s  f1err=%s f2err=%s  sign((x-2)lnx)=%d sign=%d" %
              (mp.nstr(x,2),mp.nstr(q,2),mp.nstr(num,14),mp.nstr(abs(num-f1),3),mp.nstr(abs(num-f2),3),
               mp.sign((x-2)*log(x)), mp.sign(num)))
