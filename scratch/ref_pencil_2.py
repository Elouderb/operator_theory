from mpmath import mp, mpf, findroot, log, exp, sin, cos, pi
mp.dps=40
om=pi/log(2); eps=mpf('0.9')/om
G=lambda x: log(x)+eps*sin(om*log(x))
Gpp=lambda x: -(1+eps*om*cos(om*log(x))+eps*om**2*sin(om*log(x)))/x**2
for x in ['0.3','0.6','3','5']:
    print("G''(%s) = %s"%(x, mp.nstr(Gpp(mpf(x)),6)))
# slice b=2 : G(a)+ln2 = G(a+2)
h=lambda a: G(a)+log(2)-G(a+2)
for s in ['1.17','2.0','3.72']:
    r=findroot(h, mpf(s)); print("b=2 root:", mp.nstr(r,16), " resid", mp.nstr(h(r),3))
# slice b = 1.232699881906187...
b2=2**(1-mpf('2.193392138216696306210367')/pi)
h2=lambda a: G(a)+G(b2)-G(a+b2)
for s in ['1.2327','2.13','4.365']:
    r=findroot(h2, mpf(s)); print("b=b1 root:", mp.nstr(r,16), " resid", mp.nstr(h2(r),3))
# count roots on b=2 slice over a grid
import mpmath
prev=None; cnt=0
x=mpf('0.01')
while x<60:
    v=h(x)
    if prev is not None and prev*v<0: cnt+=1
    prev=v; x+= mpf('0.005')
print("sign changes on b=2 slice a in (0.01,60):", cnt)
