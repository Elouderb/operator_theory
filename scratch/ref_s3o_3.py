import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from ref_s3o_lib import *
mp.dps=50
print("=== C. eta' by telescoping (exact), cross-check vs numeric diff ===")
for (qs,as_) in [('0.5','0.8'),('0.75','0.9'),('0.9','0.95')]:
    q,a=mpf(qs),mpf(as_); Ev=E(q,a); L=Ev.L
    kap=Phi(q,a)/(1-q); m=log(kap)/log(Ev.lm)
    print(f" (q,a)=({qs},{as_})  L={mp.nstr(L,8)} lam={mp.nstr(Ev.lm,6)} kappa={mp.nstr(kap,6)} m={mp.nstr(m,8)}")
    for d in ['1e-4','1','1e2','1e4','1e6','1e8','1e10']:
        y=L+mpf(d)
        a1=Ev.etap(y); a2=diff(lambda t:Ev.eta(t),y)
        print(f"    y=L+{d:5s} eta'_tel={mp.nstr(a1,12)}  eta'_num={mp.nstr(a2,12)}  m={mp.nstr(m,8)}  above_m={a1>m}")
