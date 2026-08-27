import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from mpmath import mp, mpf, log, exp, diff, re as RE
mp.dps = 30
import test_base_monotonicity as B
from test_super_root_path import K, T, eq_, ap_, Lq
B.mp.dps = 30
FD=mpf(10)**-12
def Dfd(q,a,s):
    t=B.sy(q,a); return (B.v(q,B.ys(q,t+FD),s)-B.v(q,B.ys(q,t-FD),s))/(2*FD)
print("Lemma 3.1: D(s*)=D*, v''(s*)=Q''(s*)D*/lam, D'(s*) closed form")
for q,fr in [(mpf('0.5'),'0.05'),(mpf('0.5'),'0.5'),(mpf('0.5'),'0.95'),(mpf('0.9'),'0.5'),(mpf(1),'0.5'),(mpf(1),'0.9')]:
    lo,hi=eq_(q),ap_(q); a=lo+(hi-lo)*mpf(fr)
    lm=RE(K(q,a).lm); ss=B.sy(q,Lq(q,a)); Ds=-log(lm)/(1-lm); qpp=B.Qpp(q,ss)
    d_at = Dfd(q,a,ss)
    v2 = RE(diff(lambda z: B.v(q,a,z), ss, 2))
    dp = (Dfd(q,a,ss+mpf(10)**-6)-Dfd(q,a,ss-mpf(10)**-6))/(2*mpf(10)**-6)
    dp_cf = qpp*(1-lm+log(lm))/(lm*(1-lm)**2)
    print("  q=%-4s a=%-9s lam=%-8s |D(s*)/D*-1|=%-9s |v''err|=%-9s D'(s*)=%-11s closed=%-11s rel=%s"%(
      mp.nstr(q,3),mp.nstr(a,7),mp.nstr(lm,4),mp.nstr(abs(d_at/Ds-1),3),
      mp.nstr(abs(v2-qpp*Ds/lm),3),mp.nstr(dp,8),mp.nstr(dp_cf,8),mp.nstr(abs(dp/dp_cf-1),3)))
print("Prop 2.8 box3 in s-coords:  d_tau sigma(h) = v(sigma(h))[A(s0)-A(sigma(h))]")
def A(q,a,s):
    t=B.sy(q,a)
    def al(tt):
        aa=B.ys(q,tt); k=K(q,aa); y=B.ys(q,s)
        return RE(log(abs(k.psi(y)))/log(k.lm))
    return RE(diff(al,t,h=mpf(10)**-8))
for q,fr in [(mpf('0.5'),'0.3'),(mpf('0.5'),'0.8'),(mpf(1),'0.6')]:
    lo,hi=eq_(q),ap_(q); a=lo+(hi-lo)*mpf(fr); s0=B.sy(q,mpf(1)); A0=A(q,a,s0)
    prev=None; msg=[]
    for h in ['0.2','0.5','0.9','1.4','2.5']:
        hh=mpf(h); sh=B.sy(q,T(q,a,hh))
        lhs=(B.sy(q,T(q,B.ys(q,B.sy(q,a)+mpf(10)**-8),hh))-B.sy(q,T(q,B.ys(q,B.sy(q,a)-mpf(10)**-8),hh)))/(2*mpf(10)**-8)
        Ah=A(q,a,sh); rhs=B.v(q,a,sh)*(A0-Ah)
        msg.append("h=%s rel=%s"%(h,mp.nstr(abs(lhs/rhs-1),2)))
        prev=Ah
    print("  q=%s a=%s : %s"%(mp.nstr(q,3),mp.nstr(a,6)," ".join(msg)))
