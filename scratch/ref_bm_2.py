import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from mpmath import mp, mpf, log, exp, diff, re as RE
mp.dps = 45
import test_base_monotonicity as B
from test_super_root_path import K, T, eq_, ap_
B.mp.dps = 45
def rep(q,a,s,N):
    _,_,_,Ds = B.data(q,a); return Ds + B.v(q,a,s)*(B.Xi_inf(q,a)-B.Sigma(q,a,s,N))
def Dfd(q,a,s,h):
    t=B.sy(q,a); return (B.v(q,B.ys(q,t+h),s)-B.v(q,B.ys(q,t-h),s))/(2*h)
for q,fr in [(mpf('0.5'),'0.5'),(mpf('0.5'),'0.9'),(mpf(1),'0.9')]:
    lo,hi=eq_(q),ap_(q); a=lo+(hi-lo)*mpf(fr); lm=RE(K(q,a).lm)
    s=B.sy(q,T(q,a,mpf('0.5'))); tau=B.sy(q,a)
    d = Dfd(q,a,s,mpf(10)**-14); r=rep(q,a,s,800)
    # (2.1) residual with the same D
    Hs = B.Q(q,s)+tau
    lhs = Dfd(q,a,Hs,mpf(10)**-14); rhs = B.Qp(q,s)*d - B.vp(q,a,Hs)
    # (2.2) residual
    r22 = B.vp(q,a,Hs) - (B.vp(q,a,s) + B.Qpp(q,s)/B.Qp(q,s)*B.v(q,a,s))
    print("q=%s a=%s lam=%s" % (mp.nstr(q,3),mp.nstr(a,6),mp.nstr(lm,4)))
    print("   D(fd 1e-14)=%s  rep(N=800)=%s  relerr=%s" % (mp.nstr(d,20),mp.nstr(r,20),mp.nstr(abs(r-d)/abs(d),3)))
    print("   (2.1) resid=%s   (2.2) resid=%s" % (mp.nstr(abs(lhs-rhs),3), mp.nstr(abs(r22),3)))
