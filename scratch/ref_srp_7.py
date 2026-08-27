import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from mpmath import mp, mpf, diff
import test_super_root_path as S
mp.dps=25
V,T = S.V,S.T
da=mpf(10)**-10; dh=mpf(10)**-8
def D(q,a,y): return (V(q,a+da,y)-V(q,a-da,y))/(2*da)
def R(q,a,h): return (T(q,a+da,h)-T(q,a-da,h))/(2*da)
print("=== N. variational eqn  dR/dh = D(T(h)) + V'(T(h)) R(h)  (Prop 2.6, source of the boxed integral) ===")
for (qs,astr,hs) in [('0.5','1.05','0.5'),('0.5','1.05','2'),('1','1.10','1.5'),('0.9','0.95','0.75')]:
    q=mpf(qs); a=mpf(astr); h=mpf(hs)
    lhs=(R(q,a,h+dh)-R(q,a,h-dh))/(2*dh)
    y=T(q,a,h); Vp=diff(lambda z: V(q,a,z), y)
    rhs=D(q,a,y)+Vp*R(q,a,h)
    print(f"  q={qs} a={astr} h={hs}: dR/dh={mp.nstr(lhs,10)}  D+V'R={mp.nstr(rhs,10)}  rel={mp.nstr(abs(lhs-rhs)/abs(rhs),3)}")
print()
print("=== O. Prop 2.7:  D(L)=(-ln lam/(1-lam)) d_a f(L)  and  d_a L = d_a f(L)/(1-lam) ===")
from test_super_root_path import Lq, eq_, ap_, fq
for (qs,astr) in [('0.5','1.05'),('0.9','0.95'),('1','1.2')]:
    q=mpf(qs); a=mpf(astr)
    if not(eq_(q)<a<ap_(q)): continue
    L=Lq(q,a); lam=diff(lambda z: fq(q,a,z), L)
    d_afL=(fq(q,a+da,L)-fq(q,a-da,L))/(2*da)
    pred=(-mp.log(lam)/(1-lam))*d_afL
    d_aL=(Lq(q,a+da)-Lq(q,a-da))/(2*da)
    print(f"  q={qs} a={astr}: L={mp.nstr(L,10)} lam={mp.nstr(lam,8)} D(L)={mp.nstr(D(q,a,L),10)} pred={mp.nstr(pred,10)}")
    print(f"        d_a L={mp.nstr(d_aL,10)}  d_af(L)/(1-lam)={mp.nstr(d_afL/(1-lam),10)}")
