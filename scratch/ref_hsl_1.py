import sys, os
sys.path.insert(0, os.path.abspath('tests'))
from mpmath import mp, mpf, log, exp, e, findroot, diff
import test_third_strip as TS
import test_tetration_derivatives as TD
mp.dps = 30

print("== R1 window geometry ==")
for s in ['0.5','0.8','0.95']:
    a=mpf(s); qs=findroot(lambda t: TS.e_q(t)-a, mpf('0.5'))
    print(" a=%s q*(a)=%s  e_q*=%s  a_+(q*)=%s" % (s, mp.nstr(qs,10), mp.nstr(TS.e_q(qs),10), mp.nstr(TS.a_plus(qs),10)))
for s in ['1.05','1.2','1.4','1.444']:
    a=mpf(s); qm=findroot(lambda t: TS.a_plus(t)-a, mpf('0.5'))
    print(" a=%s q_-(a)=%s  a_+(q_-)=%s  lam at q_-+1e-6 = %s" % (s, mp.nstr(qm,10), mp.nstr(TS.a_plus(qm),10), mp.nstr(TS.mult(qm+mpf('1e-6'),a),8)))
print(" a_+(1)=%s e^(1/e)=%s ; e_q(1-1e-9)=%s" % (mp.nstr(TS.a_plus(mpf('0.999999999')),12), mp.nstr(exp(1/e),12), mp.nstr(TS.e_q(mpf('0.999999999')),12)))

print("== R3 kappa' sign ==")
def kap(q,w): return log(w) if q==1 else ((1-q)*w+q*log(w))/((1-q)*w+q)
for q in ['0.2','0.5','0.9','1']:
    qq=mpf(q)
    bad=[]
    for i in range(1,200):
        w=mpf(i)/40   # up to 5 > e
        d=diff(lambda t: kap(qq,t), w)
        if d<=0: bad.append((mp.nstr(w,6),mp.nstr(d,6)))
    print("  q=%s kappa'<=0 at %d of 199 grid pts (w up to 4.975); first: %s" % (q,len(bad),bad[:2]))
    # theoretical: positive iff q/w + (1-q)(2-ln w) > 0
