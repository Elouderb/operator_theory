import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from ref_s3o_lib import *
print("=== D. is eta' >= m = ln kappa/ln lam on (L,inf)?  monotone? (two precisions) ===")
for (qs,as_) in [('0.5','0.8'),('0.75','0.9'),('0.25','0.9'),('0.5','0.72')]:
    for dps in (30,60):
        mp.dps=dps
        q,a=mpf(qs),mpf(as_); Ev=E(q,a); L=Ev.L
        m=log(Phi(q,a)/(1-q))/log(Ev.lm)
        ys=[L+mpf(10)**(mpf(k)/8) for k in range(-32,41)]
        ev=[Ev.etap(y) for y in ys]
        mono=all(ev[i]>ev[i+1] for i in range(len(ev)-1))
        below=[(mp.nstr(ys[i]-L,3),mp.nstr(ev[i],10)) for i in range(len(ev)) if ev[i]<m]
        print(f" ({qs},{as_}) dps={dps} m={mp.nstr(m,10)} min={mp.nstr(min(ev),10)} tail={mp.nstr(ev[-1],10)} strictly_dec={mono} #below_m={len(below)} {below[:3]}")
