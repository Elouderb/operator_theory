from mpmath import mp, mpf, quad, exp, log, lambertw, power
mp.dps = 45
def tower(x, n):
    y = x
    for _ in range(n-1): y = exp(y*log(x))
    return y
print("O4 quadrature n=2..7:")
vals=[]
for n in range(2,8):
    v = quad(lambda x,n=n: tower(x,n), [0,1], method='tanh-sinh')
    vals.append(v); print("  n=%d %s" % (n, mp.nstr(v, 31)))
print("file:  0.783430510712134 0.573121567043620 0.731339779891571 0.597577634945715 0.710658941398367 0.608823667489709")
# deformed table
print("deformed D(q):")
for q in [mpf(1)/4, mpf(1)/2, mpf(3)/4]:
    al = (1-q)/q
    Mq = lambda x: lambertw(al*exp(x*log(x))*exp(al*x*x)).real/al
    D = quad(Mq, [0,1], method='tanh-sinh')
    Dg = quad(Mq, [0,mpf(1)/2,1])
    print("  q=%s  ts=%s" % (mp.nstr(q,4), mp.nstr(D,31)))
    print("        gl=%s  diff=%s" % (mp.nstr(Dg,31), mp.nstr(abs(D-Dg),3)))
