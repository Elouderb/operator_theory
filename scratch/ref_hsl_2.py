import sys, os
sys.path.insert(0, os.path.abspath('tests'))
from mpmath import mp, mpf, log, exp, e, findroot, diff, linspace
import test_third_strip as TS
import test_tetration_derivatives as TD
mp.dps = 25
PAIRS=[('0.3','1.02'),('0.5','1.12'),('0.7','1.2'),('0.9','1.3'),('1','1.4')]
print("== R2 Upsilon monotone on (0,L), upper window ==")
for qs,as_ in PAIRS:
    q=mpf(qs); a=mpf(as_)
    ap = exp(1/e) if q==1 else TS.a_plus(q)
    if not (1<a<ap):
        print("  SKIP q=%s a=%s (a_+=%s)"%(qs,as_,mp.nstr(ap,8))); continue
    S=TD.strip(q,a); L=S['L']; V=S['V']
    # fine grid incl near 0
    zs=[L*mpf(t) for t in ['1e-6','1e-4','1e-3','0.01','0.05','0.1','0.2','0.3','0.4','0.5','0.6','0.7','0.8','0.9','0.95','0.99','0.999']]
    U=[V(z)/z for z in zs]
    dec=all(U[i]>U[i+1] for i in range(len(U)-1))
    pos=all(u>0 for u in U)
    print("  q=%s a=%s L=%s lam=%s  decreasing=%s positive=%s  U(1e-6L)=%s U(.999L)=%s  ln a=%s"%(
        qs,as_,mp.nstr(L,8),mp.nstr(S['lam'],8),dec,pos,mp.nstr(U[0],8),mp.nstr(U[-1],6),mp.nstr(log(a),8)))
    # crossing t_* with ln a must lie in (1,a)
    ts=findroot(lambda z: V(z)/z-log(a), (1+a)/2)
    print("     t_*=%s in (1,%s)? %s"%(mp.nstr(ts,10),as_,bool(1<ts<a)))
