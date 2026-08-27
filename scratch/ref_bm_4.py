import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from mpmath import mp, mpf, log, exp, re as RE
mp.dps = 30
import test_base_monotonicity as B
from test_super_root_path import K, T, eq_, ap_
B.mp.dps = 30
FD = mpf(10)**-12
def Dfd(q,a,s):
    t=B.sy(q,a); return (B.v(q,B.ys(q,t+FD),s)-B.v(q,B.ys(q,t-FD),s))/(2*FD)
def probe(q,a,hs):
    lm=RE(K(q,a).lm); Ds=-log(lm)/(1-lm); Xi=B.Xi_inf(q,a)
    mu,ml,dmin=mpf(10),mpf(10),mpf(10)
    for h in hs:
        s=B.sy(q,T(q,a,h)); vv=B.v(q,a,s)
        if abs(vv)<mpf(10)**-14: continue
        d=Dfd(q,a,s); mu=min(mu,(d-Ds)/vv/Xi); ml=min(ml,d/Ds); dmin=min(dmin,d)
    return lm,Ds,mu,ml,dmin
print("UPPER end (a -> a_+):  q  frac  a  lam  1-Sig/Xi  D/D*  minD")
HU=[mpf('0.02'),mpf('0.1'),mpf('0.3'),mpf('0.6'),mpf(1),mpf(2),mpf(5)]
for q in [mpf('0.5'),mpf(1)]:
    lo,hi=eq_(q),ap_(q)
    for fr in ['0.999','0.9995','0.9999','0.99999']:
        a=lo+(hi-lo)*mpf(fr)
        try: lm,Ds,mu,ml,dmin=probe(q,a,HU)
        except Exception as ex: print("  %s %s FAIL %s"%(mp.nstr(q,3),fr,str(ex)[:50])); continue
        print("  %-5s %-9s %-10s lam=%-9s %-9s %-8s %s"%(mp.nstr(q,3),fr,mp.nstr(a,8),
              mp.nstr(lm,6),mp.nstr(mu,5),mp.nstr(ml,6),mp.nstr(dmin,5)))
print("LOWER end (a -> e_q):  q  frac  a  lam  D*  D/D*  minD")
HL=[mpf(0),mpf('0.05'),mpf('0.25'),mpf('0.5'),mpf(1),mpf(2),mpf(5)]
for q in [mpf('0.5'),mpf('0.9'),mpf('0.1')]:
    lo,hi=eq_(q),ap_(q)
    for fr in ['0.001','0.0001','0.00001','0.000001']:
        a=lo+(hi-lo)*mpf(fr)
        try: lm,Ds,mu,ml,dmin=probe(q,a,HL)
        except Exception as ex: print("  %s %s FAIL %s"%(mp.nstr(q,3),fr,str(ex)[:50])); continue
        print("  %-5s %-9s %-12s lam=%-10s D*=%-8s %-9s %s"%(mp.nstr(q,3),fr,mp.nstr(a,10),
              mp.nstr(lm,4),mp.nstr(Ds,5),mp.nstr(ml,5),mp.nstr(dmin,5)))
