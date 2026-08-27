import os, sys
sys.path.insert(0, '/home/ethos/Math/operator_theory/tests')
from mpmath import mp, mpf, log, exp, diff, re as RE, e as E
import test_base_monotonicity as B
from test_super_root_path import K, T, eq_, ap_, Lq
mp.dps = 25
def rep(q,a,s,N):
    _,_,_,Ds = B.data(q,a)
    return Ds + B.v(q,a,s)*(B.Xi_inf(q,a) - B.Sigma(q,a,s,N))
def Dfd(q,a,s,h):
    t = B.sy(q,a)
    return (B.v(q, B.ys(q,t+h), s) - B.v(q, B.ys(q,t-h), s))/(2*h)
print("q      a         lam      s(h=0.5)   |  D(fd 1e-6)   D(fd 1e-8)  D(fd 1e-10) | rep N=45   rep N=400")
for q,fr in [(mpf('0.5'),'0.5'),(mpf('0.5'),'0.9'),(mpf('0.9'),'0.5'),(mpf(1),'0.5'),(mpf(1),'0.9')]:
    lo,hi = eq_(q), ap_(q); a = lo + (hi-lo)*mpf(fr)
    lm = RE(K(q,a).lm)
    s = B.sy(q, T(q,a,mpf('0.5')))
    d6, d8, d10 = Dfd(q,a,s,mpf(10)**-6), Dfd(q,a,s,mpf(10)**-8), Dfd(q,a,s,mpf(10)**-10)
    r45, r400 = rep(q,a,s,45), rep(q,a,s,400)
    print("%-5s %-9s %-8s %-10s | %s %s %s | %s %s" % (mp.nstr(q,3), mp.nstr(a,6), mp.nstr(lm,4),
        mp.nstr(s,4), mp.nstr(d6,12), mp.nstr(d8,12), mp.nstr(d10,12), mp.nstr(r45,12), mp.nstr(r400,12)))
    print("      relerr rep400 vs fd1e-10 = %s ; rep45 vs rep400 = %s" % (
        mp.nstr(abs(r400-d10)/abs(d10),3), mp.nstr(abs(r45-r400)/abs(r400),3)))
