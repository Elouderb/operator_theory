import sys, os
sys.path.insert(0, os.path.abspath('tests'))
from mpmath import mp, mpf, log, exp, e, findroot, diff, quad
import test_third_strip as TS
import test_tetration_derivatives as TD
mp.dps = 25
print("== R4 Cor A.6.1 at a=1.3, regular tetration vs a^h ==")
a=mpf('1.3'); K=TS.regular_tetration(a)
for hs in ['-0.9','-0.5','0.25','0.5','0.75','1.5','3','8']:
    h=mpf(hs); t=K.T(h); p=a**h
    print("  h=%6s  a^^h=%s  a^h=%s  diff=%s"%(hs,mp.nstr(t,12),mp.nstr(p,12),mp.nstr(t-p,8)))
print("== R5 lower window a<1 spot check (A.6') ==")
for qs,as_ in [('0.4','0.58402'),('0.5','0.81714'),('0.2','0.3')]:
    q=mpf(qs); a=mpf(as_)
    if not (TS.e_q(q)<a<TS.a_plus(q)): print("  SKIP",qs,as_); continue
    K=TS.K_of(q,a)
    row=[]
    for hs in ['-2','-0.5','0.5','1.5','3']:
        h=mpf(hs); row.append((hs, 1 if K.T(h)>a**h else -1))
    print("  q=%s a=%s sign(T-a^h): %s   (expect +,+,-,+,+ i.e. sign(1-a) off [0,1], sign(a-1) on (0,1))"%(qs,as_,row))
