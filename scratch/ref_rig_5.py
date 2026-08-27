import sys; sys.path.insert(0,'scratch')
from ref_rig_common import *
from mpmath import mp, mpf, sqrt, exp, sin, cos, pi, diff, log
mp.dps = 30
def phi(x):
    z = 1-4*(x-3)**2
    if z<=0: return mpf(0)
    return exp(mpf(1))*exp(-1/z)
def alpha(x): return (x+sqrt(x*x-4*x))/2
def ThA(x):
    y=mpf(x); k=0
    while y>mpf('3.5'):
        if y<4: return mpf(0)
        y=alpha(y); k+=1
        if k>300: return mpf(0)
    if y<mpf('2.5'): return mpf(0)
    return phi(y)
dThA  = lambda x: diff(ThA,mpf(x))
d2ThA = lambda x: diff(ThA,mpf(x),2)
epsA=mpf('0.09')
lamA  = lambda t: epsA*(1-t)*sin(2*pi*t)
dlamA = lambda t: epsA*(-sin(2*pi*t)+2*pi*(1-t)*cos(2*pi*t))
PA = make(ThA,dThA,d2ThA,lamA,dlamA)
# checks: F1 for ThA, ||ThA'||, monotonicity of Phi_t
print('F1(ThA) at a=2.7,3.2,5,11:', [mp.nstr(ThA(a)+ThA(a/(a-1))-ThA(a*a/(a-1)),4) for a in [mpf('2.7'),mpf('3.2'),mpf(5),mpf(11)]])
print('ThA support probe:', [(mp.nstr(x,4),mp.nstr(ThA(x),4)) for x in ['2.4','3.0','4.5','4.6','12','13.2']])
def Phit_inv(S,t):
    lo,hi=mpf('1e-8'),mpf(1)
    f=lambda z: PA['Phi'](z,t)-S
    while f(hi)<0: hi*=2
    while f(lo)>0: lo/=2
    for _ in range(200):
        m=(lo+hi)/2
        if f(m)>0: hi=m
        else: lo=m
    return (lo+hi)/2
def N(a,b,t):
    S=PA['Phi'](a,t)+PA['Phi'](b,t); y=Phit_inv(S,t)
    return PA['u'](a,t)+PA['u'](b,t)-PA['u'](y,t)
b=mpf('1.1')
print('L1 point a=11: N =',[ (ts,mp.nstr(N(mpf(11),b,mpf(ts)),5)) for ts in ['0.35','0.45','0.55']])
print('claimed first extra zero t=0.35 a=4.78632048243: N =', mp.nstr(N(mpf('4.78632048243'),b,mpf('0.35')),6))
for d in ['-0.02','-0.005','0.005','0.02']:
    a=mpf('4.78632048243')+mpf(d)
    print('   a+%s : N=%s'%(d,mp.nstr(N(a,b,mpf('0.35')),6)))

print('--- zero counts, b=1.1, a in [1.05,120] ---')
import itertools
for ts,claim in [('0.35',(98,97)),('0.45',(102,101)),('0.55',(76,75))]:
    t=mpf(ts)
    for n in (400,1200):
        vals=[]
        for i in range(n+1):
            a=mpf('1.05')+(mpf(120)-mpf('1.05'))*mpf(i)/n
            vals.append((a,N(a,b,t)))
        sc=sum(1 for i in range(n) if (vals[i][1]<0)!=(vals[i+1][1]<0))
        print('t=%s n=%d sign changes=%d  (file claims %d zeros / %d off-L1 at n=400)'%(ts,n,sc,claim[0],claim[1]))
    # omega monotonicity over same grid
    inc=0
    prev=PA['omega'](mpf('1.05'),t)
    for i in range(1,401):
        a=mpf('1.05')+(mpf(120)-mpf('1.05'))*mpf(i)/400
        cur=PA['omega'](a,t)
        if cur>prev: inc+=1
        prev=cur
    print('   omega_t increasing on %d/400 steps (file claims 137/400)'%inc)
# Construction A control
PC = make(lambda x: mpf(0), lambda x: mpf(0), lambda x: mpf(0), lambda t: mpf(0), lambda t: mpf(0))
PA_save=PA
PA=PC
sc=0; prev=None
vals=[]
for i in range(401):
    a=mpf('1.05')+(mpf(120)-mpf('1.05'))*mpf(i)/400
    vals.append((a,N(a,b,mpf('0.35'))))
sc=sum(1 for i in range(400) if (vals[i][1]<0)!=(vals[i+1][1]<0))
inc=0; prev=PC['omega'](mpf('1.05'),mpf('0.35'))
for i in range(1,401):
    a=mpf('1.05')+(mpf(120)-mpf('1.05'))*mpf(i)/400
    cur=PC['omega'](a,mpf('0.35'))
    if cur>prev: inc+=1
    prev=cur
print('Construction A control: sign changes=%d, omega increasing on %d/400 steps (file: 1 zero, 0/400)'%(sc,inc))
