import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from ref_s3o_lib import *
mp.dps=30
print("=== P. does the impostor at the FILE's eps_* stay convex as h -> -inf ?  (a<1) ===",flush=True)
print("    note: eta'(T(h)) is asymptotically 1-PERIODIC in h (period |ln kappa| in ln y = 1 in h),",flush=True)
print("    so it locks phase with p_eps = eps(cos 2 pi h - 1).",flush=True)
for (qs,as_) in [('0.75','0.9'),('0.5','0.8'),('0.5','0.72'),('0.25','0.9')]:
    q,a=mpf(qs),mpf(as_); Ev=E(q,a); K=Ev.K; l=log(K.lm)
    m=log(Phi(q,a)/(1-q))/l; es=m*l**2/(4*pi*sqrt(pi**2+m**2*l**2))
    print(f"  ({qs},{as_}) eps_*(m=ln k/ln l)={mp.nstr(es,6)}",flush=True)
    for (h0,h1) in [(mpf(-3),mpf(-2)),(mpf(-13),mpf(-12)),(mpf(-25),mpf(-24)),(mpf(-40),mpf(-39)),(mpf(-70),mpf(-69))]:
        best=None; bw=None; h=h0
        while h<=h1:
            th=2*pi*h
            T=K.psiinv(K.lm**h*exp(es*(cos(th)-1))*K.psi(1))
            Q=-4*pi**2*es*cos(th)+(l-2*pi*es*sin(th))**2*Ev.etap(T)
            if best is None or Q<best: best,bw=Q,h
            h+=mpf(1)/40
        print(f"     h in [{h0},{h1}]: min Q={mp.nstr(best,6):14s} at h={mp.nstr(bw,6):10s} {'OK' if best>=0 else '*** FAILS ***'}",flush=True)
