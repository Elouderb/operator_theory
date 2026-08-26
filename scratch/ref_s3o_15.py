import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from ref_s3o_lib import *
mp.dps=30
print("=== N. sharpness of eps_*: min over h of Q(h)=p''+(l+p')^2 eta'(T_eps(h)); sign(sigma T'')=sign Q ===",flush=True)
for (qs,as_) in [('0.5','0.8'),('0.75','0.9'),('0.5','1.15'),('0.75','1.2')]:
    q,a=mpf(qs),mpf(as_); Ev=E(q,a); K=Ev.K; l=log(K.lm)
    if a<1:
        m=log(Phi(q,a)/(1-q))/l; wins=[(mpf(-13),mpf(-12)),(mpf(-2),mpf(5))]
    else:
        m=mpf(1); hmin=log(K.psi(e_q(q))/K.psi(1))/l-1; wins=[(mpf(4),mpf(5)),(hmin+mpf('0.05'),mpf(3))]
    es=m*l**2/(4*pi*sqrt(pi**2+m**2*l**2))
    print(f"  ({qs},{as_}) l={mp.nstr(l,6)} m_used={mp.nstr(m,6)} eps_*={mp.nstr(es,6)}",flush=True)
    for r in ['1','1.05','1.2','1.5','2','3','4']:
        eps=mpf(r)*es; best=None; bw=None
        for (h0,h1) in wins:
            h=h0
            while h<=h1:
                th=2*pi*h
                T=K.psiinv(K.lm**h*exp(eps*(cos(th)-1))*K.psi(1))
                Q=-4*pi**2*eps*cos(th)+(l-2*pi*eps*sin(th))**2*Ev.etap(T)
                if best is None or Q<best: best,bw=Q,h
                h+=mpf(1)/40
        print(f"     eps={r:5s}*eps_*  min Q={mp.nstr(best,6):14s} at h={mp.nstr(bw,6):10s} {'OK' if best>=0 else 'FAILS'}",flush=True)
