import sys, os
sys.path.insert(0, os.path.abspath('tests'))
from mpmath import mp, mpf, log, exp, e, diff
import test_third_strip as TS, test_tetration_derivatives as TD
mp.dps=22
print("== R8: Lemma A.4 follows from third_strip_order Thm 3.1 (eta'>1, eta<0 on (0,L)) ==")
for qs,as_ in [('0.5','1.12'),('0.9','1.3'),('1','1.4')]:
    q,a=mpf(qs),mpf(as_)
    S=TD.strip(q,a); L=S['L']; V=S['V']; l=log(S['lam'])
    eta=lambda z: V(z)/l
    rows=[]
    for t in ['0.001','0.05','0.2','0.5','0.8','0.95','0.999']:
        z=L*mpf(t); ep=diff(eta,z); en=eta(z)
        rows.append((t, mp.nstr(en,6), mp.nstr(ep,6), mp.nstr(ep*z-en,6)))
    print("  q=%s a=%s: (z/L, eta, eta', eta'z-eta)"%(qs,as_))
    for r in rows: print("     ",r)
