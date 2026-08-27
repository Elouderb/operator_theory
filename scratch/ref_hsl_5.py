import sys, os, time
sys.path.insert(0, os.path.abspath('tests'))
from mpmath import mp, mpf, log, exp, e
import test_third_strip as TS
import test_tetration_derivatives as TD
mp.dps = 25
d=mpf('1e-5')
def T4of(q,a):
    S=TD.strip(q,a); p0,p1,K5,T4=TD.fourth_strip(S,a); return T4
print("== R7 independent k=4 sign-law spot checks ==")
for qs,as_,ys in [('0.5','1.15','0.5'),('0.7','1.2','2'),('0.9','1.3','-0.5')]:
    q,a,y=mpf(qs),mpf(as_),mpf(ys)
    t0=time.time()
    f0=T4of(q,a); fp=T4of(q+d,a); fm=T4of(q-d,a)
    val=f0(y); dq=(fp(y)-fm(y))/(2*d)
    tet=TS.regular_tetration(a).T(y)
    pent=T4of(mpf(1),a)(y)
    print("  q=%s a=%s y=%5s: T4=%s  a^^y=%s  a[5]y=%s"%(qs,as_,ys,mp.nstr(val,10),mp.nstr(tet,10),mp.nstr(pent,10)))
    print("     dqT4=%s  sign=%d ; sign(T4-a^^y)=%d ; sign(a[5]y-T4)=%d   [%.0fs]"%(
        mp.nstr(dq,8), (1 if dq>0 else -1), (1 if val>tet else -1), (1 if pent>val else -1), time.time()-t0))
