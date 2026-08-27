import sys; sys.path.insert(0,'scratch')
from ref_rig_common import *
from mpmath import mp, mpf, log
mp.dps = 25
# margin in (Einfty): need eps*(1-t)^2 * Theta(x) < -ln x on (0,1)
best=mpf(0);arg=None
for i in range(1,60000):
    x=mpf('0.2')+mpf('0.6')*mpf(i)/60000
    v=Th_B(x)/(-log(x))
    if v>best: best,arg=v,x
print('max Theta/(-ln x) on (0.2,0.8) =',mp.nstr(best,10),'at',mp.nstr(arg,8))
print(' => (Einfty) holds for all t iff eps*(1-t)^2 < ',mp.nstr(1/best,10))
# margin in (E0): need eps*t^2*Theta(x) < x
best2=mpf(0)
for i in range(1,60000):
    x=mpf('0.2')+mpf('0.6')*mpf(i)/60000
    v=Th_B(x)/x
    if v>best2: best2=v
print(' => (E0) (even without Theta>=0) holds iff eps*t^2 <',mp.nstr(1/best2,10))
# sharpness of concavity: find eps where min W_t first < 0
def minW(eps,t):
    P=make(Th_B,dTh_B,d2Th_B,lambda s: eps*s*(1-s), lambda s: eps*(1-2*s))
    m=mpf('1e99')
    for i in range(4001):
        x=mpf('0.15')+mpf('0.75')*mpf(i)/4000
        w=P['W'](x,t)
        if w<m: m=w
    return m
for e in ['0.001','0.002','0.004','0.008','0.02']:
    e=mpf(e)
    print('eps=%s  minW(t=.25)=%s  minW(t=.5)=%s  minW(t=.75)=%s'%(
        mp.nstr(e,4),mp.nstr(minW(e,mpf('0.25')),6),mp.nstr(minW(e,mpf('0.5')),6),mp.nstr(minW(e,mpf('0.75')),6)))
