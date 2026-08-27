import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from mpmath import mp, mpf, log, exp, re as RE
mp.dps = 30
import test_base_monotonicity as B
from test_super_root_path import K, eq_, ap_, Lq
B.mp.dps = 30
print("Thm 2.6 lower half: claim v'(s) > ln lam for ALL s>s* in the basin (a<1).")
print("Basin for a<=1 is X, so y ranges to +oo; Lemma 2.3 needs ln y < 2 + q/((1-q)y).")
print(" q     a          lam      y        Q''(s)      v'(s)       ln lam     v'-lnlam")
for q,fr in [(mpf('0.5'),'0.01'),(mpf('0.5'),'0.30'),(mpf('0.5'),'0.55'),(mpf('0.9'),'0.30'),(mpf('0.1'),'0.30')]:
    lo,hi=eq_(q),ap_(q); a=lo+(hi-lo)*mpf(fr)
    if a>=1: continue
    lm=RE(K(q,a).lm); ll=log(lm)
    for y in [mpf(3),mpf(8),mpf(20),mpf(200),mpf(10)**5,mpf(10)**12]:
        s=B.sy(q,y); qpp=B.Qpp(q,s); vv=B.vp(q,a,s)
        flag = "  <-- VIOLATION" if vv <= ll else ""
        print(" %-5s %-10s %-8s %-8s %-11s %-11s %-10s %s%s"%(mp.nstr(q,3),mp.nstr(a,7),
          mp.nstr(lm,4),mp.nstr(y,4),mp.nstr(qpp,4),mp.nstr(vv,6),mp.nstr(ll,5),mp.nstr(vv-ll,4),flag))
