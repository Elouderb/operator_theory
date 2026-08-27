import sys; sys.path.insert(0,'scratch')
from ref_rig_common import *
from mpmath import mp, mpf, diff, linspace
mp.dps = 30

# 1. verify analytic derivatives of Th_B against numeric diff
for x in ['0.25','0.35','0.5','0.62','0.78']:
    x=mpf(x)
    print('x',x,'d err',mp.nstr(dTh_B(x)-diff(Th_B,x),5),'d2 err',mp.nstr(d2Th_B(x)-diff(Th_B,x,2),5))

# 2. sup norms
def supabs(f,lo,hi,n=4000):
    best=mpf(0); arg=None
    for i in range(n+1):
        x=lo+(hi-lo)*mpf(i)/n
        v=abs(f(x))
        if v>best: best, arg = v, x
    return best,arg
n1,a1=supabs(dTh_B,mpf('0.2'),mpf('0.8'),20000)
n2,a2=supabs(d2Th_B,mpf('0.2'),mpf('0.8'),20000)
print('||Th_B||_inf', mp.nstr(supabs(Th_B,mpf('0.2'),mpf('0.8'),20000)[0],10))
print("||Th_B'||_inf", mp.nstr(n1,10), 'at', mp.nstr(a1,8))
print("||Th_B''||_inf", mp.nstr(n2,10), 'at', mp.nstr(a2,8))
epsmax = min(1/n1, mpf('25')/16/(9*n2+50*n1), mpf(1))
print('eps_max stated 6.33e-4 ; computed', mp.nstr(epsmax,10))
