import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from mpmath import mp, mpf, log, exp, re as RE
mp.dps = 30
import test_base_monotonicity as B
from test_super_root_path import K, T, eq_, ap_, Lq
B.mp.dps = 30
FD = mpf(10)**-12
def Dfd(q,a,s):
    t=B.sy(q,a); return (B.v(q,B.ys(q,t+FD),s)-B.v(q,B.ys(q,t-FD),s))/(2*FD)
HS = [mpf('0.05'),mpf('0.25'),mpf('0.5'),mpf(1),mpf(2),mpf(4),mpf(8)]
def row(q,a):
    lm=RE(K(q,a).lm); Ds=-log(lm)/(1-lm); Xi=B.Xi_inf(q,a)
    mu, ml, dmin, emin = mpf(10), mpf(10), mpf(10), mpf(10)
    hs = [h for h in HS] + ([mpf(0)] if q<1 else [])
    for h in hs:
        s=B.sy(q,T(q,a,h)); vv=B.v(q,a,s); d=Dfd(q,a,s)
        if abs(vv) < mpf(10)**-14: continue
        XiS=(d-Ds)/vv                      # = Xi_inf - Sigma  (exact, no truncation)
        mu=min(mu, XiS/Xi); ml=min(ml, d/Ds); dmin=min(dmin,d)
        emin=min(emin, B.eps(q,a,s))
    return lm, mu, ml, dmin, emin
print("  q     frac     a          lam       1-Sig/Xi   D/D*      minD      min eps")
for q in [mpf('0.5'), mpf('0.9'), mpf(1)]:
    lo,hi=eq_(q),ap_(q)
    for fr in ['0.002','0.01','0.05','0.20','0.50','0.80','0.90','0.95','0.98','0.995']:
        a=lo+(hi-lo)*mpf(fr)
        try:
            lm,mu,ml,dmin,emin=row(q,a)
        except Exception as ex:
            print(" %-5s %-8s %-10s FAIL %s"%(mp.nstr(q,3),fr,mp.nstr(a,7),str(ex)[:40])); continue
        print(" %-5s %-8s %-10s %-9s %-10s %-9s %-9s %s"%(mp.nstr(q,3),fr,mp.nstr(a,7),
            mp.nstr(lm,4),mp.nstr(mu,5),mp.nstr(ml,5),mp.nstr(dmin,4),mp.nstr(emin,3)))
