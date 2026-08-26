import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from ref_s3o_lib import *
mp.dps=40
def etap_back(q,a,ytarget):
    """eta'(y) for y>L via the stable backward recursion, walking out to just past ytarget."""
    L=Lfix(q,a); P=Phi(q,a); y=L+mpf(10)**(-30); et=y-L; ep=mpf(1)
    while y<ytarget:
        dP=(1-q)+q/y; z=Phi(q,y)/P; et=et*dP/P; ep=ep-P*q/(y**2*dP**2)*et; y=z
    return ep,y
print("=== N. sharpness of eps_*: min over h of  Q(h)=p''+(l+p')^2 eta'(T_eps(h))  ===")
print("    (sign of sigma*T'' = sign of Q).  grid: h step 1/60 over a wide range.")
for (qs,as_) in [('0.5','0.8'),('0.75','0.9'),('0.5','1.15'),('0.75','1.2')]:
    q,a=mpf(qs),mpf(as_); K=K_of(q,a); l=log(K.lm); sig=mpf(1) if a<1 else mpf(-1)
    if a<1:
        m=log(Phi(q,a)/(1-q))/l; hlo,hhi=mpf(-14),mpf(6)
    else:
        m=mpf(1)
        hmin=log(K.psi(e_q(q))/K.psi(1))/l-1; hlo,hhi=hmin+mpf('0.02'),mpf(6)
    es=m*l**2/(4*pi*sqrt(pi**2+m**2*l**2))
    def dpsi(y):
        z,n,prod=y,0,mpf(1)
        while abs(z-K.L)>K.tol and n<20000: prod*=fp(q,a,z); z=f(q,a,z); n+=1
        return sum(k*K.c[k]*(z-K.L)**(k-1) for k in range(1,K.N+1))*prod/K.lm**n
    eta_=lambda y: K.psi(y)/dpsi(y)
    etap_=lambda y: diff(eta_,y)
    def minQ(eps):
        mq=None; arg=None
        h=hlo
        while h<=hhi:
            th=2*pi*h; pp=-4*pi**2*eps*cos(th); p1=-2*pi*eps*sin(th)
            T=K.psiinv(K.lm**h*exp(eps*(cos(th)-1))*K.psi(1))
            Q=pp+(l+p1)**2*etap_(T)
            if mq is None or Q<mq: mq,arg=Q,h
            h+=mpf(1)/60
        return mq,arg
    print(f"  ({qs},{as_}) l={mp.nstr(l,6)} m={mp.nstr(m,6)} eps_*={mp.nstr(es,6)}  h in [{mp.nstr(hlo,4)},{mp.nstr(hhi,3)}]")
    for r in ['1','1.05','1.2','1.5','2','3','4']:
        eps=mpf(r)*es; mq,arg=minQ(eps)
        print(f"     eps={r:5s}*eps_*  min_h Q = {mp.nstr(mq,6):14s} at h={mp.nstr(arg,6):10s} {'OK' if mq>=0 else 'FAILS'}")
