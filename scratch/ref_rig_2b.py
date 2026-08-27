import sys; sys.path.insert(0,'scratch')
from ref_rig_common import *
from mpmath import mp, mpf, findroot, diff
mp.dps = 30
# refine ||Th''||
best=mpf(0);arg=None
for i in range(200001):
    x=mpf('0.2')+mpf('0.6')*mpf(i)/200000
    v=abs(d2Th_B(x))
    if v>best: best,arg=v,x
print("refined ||Th_B''||_inf =", mp.nstr(best,12),'at',mp.nstr(arg,10))
eps_max = min(1/mpf('7.23452344'), mpf(25)/16/(9*best+50*mpf('7.23452344')), mpf(1))
print('eps_max =', mp.nstr(eps_max,10))

eps = mpf('0.000633')          # just under the stated bound
lam  = lambda t: eps*t*(1-t)
dlam = lambda t: eps*(1-2*t)
P = make(Th_B,dTh_B,d2Th_B,lam,dlam)

print('--- Wronskian and Phi_t positivity, eps=6.33e-4 (at/above stated bound) ---')
for t in ['0.05','0.25','0.5','0.75','0.95']:
    t=mpf(t); mn=mpf('1e99'); mnx=None; mnP=mpf('1e99')
    for i in range(0,60001):
        x=mpf('0.01')+mpf('1.19')*mpf(i)/60000     # covers [0.01,1.2] (bump + margin)
        w=P['W'](x,t)
        if w<mn: mn,mnx=w,x
        dp=P['dPhi'](x,t)
        if dp<mnP: mnP=dp
    # far field
    for i in range(1,2001):
        x=mpf(1)+mpf(i)*mpf('0.5')
        w=P['W'](x,t); dp=P['dPhi'](x,t)
        if w<mn: mn,mnx=w,x
        if dp<mnP: mnP=dp
    print('t=',t,' min W =',mp.nstr(mn,8),'at x=',mp.nstr(mnx,8),'  min Phi_t\' =',mp.nstr(mnP,8))
