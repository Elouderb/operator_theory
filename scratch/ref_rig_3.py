import sys; sys.path.insert(0,'scratch')
from ref_rig_common import *
from mpmath import mp, mpf, lambertw, exp, log, findroot
mp.dps = 25
eps = mpf('0.000633')
lam  = lambda t: eps*t*(1-t)
dlam = lambda t: eps*(1-2*t)
P = make(Th_B,dTh_B,d2Th_B,lam,dlam)

def Phiq_inv(S,q):
    al=(1-q)/q
    return lambertw(al*exp(S/q))/al
def Phit_inv(S,t):
    y = Phiq_inv(S,t).real
    if y>mpf('0.85') or y<mpf('0.15'): return y
    lo,hi=mpf('0.1'),mpf('0.9')
    f=lambda z: P['Phi'](z,t)-S
    for _ in range(120):
        m=(lo+hi)/2
        if f(m)>0: hi=m
        else: lo=m
    return (lo+hi)/2
def N(a,b,t):
    S=P['Phi'](a,t)+P['Phi'](b,t); y=Phit_inv(S,t)
    return P['u'](a,t)+P['u'](b,t)-P['u'](y,t)

# sanity: vanishing on L1
for t in ['0.25','0.5','0.75']:
    t=mpf(t)
    for b in ['1.1','2','3','1.5']:
        b=mpf(b); a=b/(b-1)
        print('L1 check t=%s b=%s  N=%s'%(mp.nstr(t,3),b,mp.nstr(N(a,b,t),5)))

bs = ['0.05','0.15','0.21','0.3','0.4','0.5','0.6','0.7','0.79','0.85','0.95','0.999',
      '1.001','1.05','1.2','1.5','2','2.5','3','4','6','9']
print('--- Family II zero scan, eps=6.33e-4 ---')
for ts in ['0.25','0.5','0.75']:
    t=mpf(ts); total=0; extra=[]
    for bs_ in bs:
        b=mpf(bs_)
        # log grid in a over (0.005, 300)
        pts=[]
        n=900
        for i in range(n+1):
            a=exp(log(mpf('0.005'))+(log(mpf(300))-log(mpf('0.005')))*mpf(i)/n)
            pts.append((a,N(a,b,t)))
        for i in range(n):
            a0,f0=pts[i]; a1,f1=pts[i+1]
            if f0==0 or (f0<0)!=(f1<0):
                lo,hi=a0,a1
                for _ in range(90):
                    m=(lo+hi)/2; fm=N(m,b,t)
                    if (fm<0)==(f0<0): lo=m
                    else: hi=m
                r=(lo+hi)/2; total+=1
                d=abs((r-1)*(b-1)-1)
                if d>mpf('1e-15'): extra.append((bs_,mp.nstr(r,12),mp.nstr(d,4)))
    print('t=%s  zeros found=%d  OFF-L1=%d  %s'%(ts,total,len(extra),extra[:5]))
