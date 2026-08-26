import os,sys
sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from test_third_strip import mp,mpf,K_of,f,finv,Phi,e_q,a_plus,Lfix,mult
from mpmath import log,exp,cos,sin,pi,sqrt,diff
mp.dps=40
def dpsi(K,y):
    z,n,prod=y,0,mpf(1)
    while abs(z-K.L)>K.tol and n<4000:
        prod*=diff(K.g,z); z=K.g(z); n+=1
    dser=sum(k*K.c[k]*(z-K.L)**(k-1) for k in range(1,K.N+1))
    return dser*prod/K.lm**n
def eta(K,y): return K.psi(y)/dpsi(K,y)
def etap(K,y): return diff(lambda t:eta(K,t),y)
def Teps(K,eps,h): return K.psiinv(K.lm**h*exp(eps*(cos(2*pi*h)-1))*K.psi(1))

print("=== A. transport identity + flow, independent re-derivation ===")
for (qs,as_,h0,eps) in [('0.5','0.8','0.37','0.01'),('0.75','1.2','1.3','0.004'),('0.25','0.9','-1.1','0.02')]:
    q,a=mpf(qs),mpf(as_); K=K_of(q,a); l=log(K.lm); h=mpf(h0); ep=mpf(eps)
    sig=mpf(1) if K.psi(1)>0 else mpf(-1)
    # T_q flow check
    Tq=lambda t:K.T(t)
    d1=diff(Tq,h); d2=diff(Tq,h,2)
    r1=d1-l*eta(K,Tq(h)); r2=d2-l**2*eta(K,Tq(h))*etap(K,Tq(h))
    # transport for perturbed
    Tp=lambda t:Teps(K,ep,t)
    u =lambda t:log(abs(K.psi(Tp(t))))
    up,upp=diff(u,h),diff(u,h,2)
    e1=diff(Tp,h)-up*eta(K,Tp(h))
    e2=diff(Tp,h,2)-eta(K,Tp(h))*(up**2*etap(K,Tp(h))+upp)
    # u' = l+p', u''=p''
    up_pred=l-2*pi*ep*sin(2*pi*h); upp_pred=-4*pi**2*ep*cos(2*pi*h)
    # generator eq eta o f = f' eta
    y=Tp(h); g1=eta(K,f(q,a,y))-diff(K.g,y)*eta(K,y)
    # Lemma 1.2  Phi(T(h)) = Phi(a) T(h-1)
    l12=Phi(q,Tp(h))-Phi(q,a)*Tp(h-1)
    l12d2=diff(lambda t:Phi(q,Tp(t)),h,2)-Phi(q,a)*diff(Tp,h-0,2)  # wrong-shift control
    l12d2b=diff(lambda t:Phi(q,Tp(t)),h,2)-Phi(q,a)*diff(Tp,h,2).__class__(diff(lambda t:Tp(t-1),h,2))
    print(f"({qs},{as_},h={h0}) sigma={int(sig)}  flowT'={mp.nstr(abs(r1),3)} T''={mp.nstr(abs(r2),3)}")
    print(f"   transport T'={mp.nstr(abs(e1),3)}  T''={mp.nstr(abs(e2),3)}  u'-pred={mp.nstr(abs(up-up_pred),3)} u''-pred={mp.nstr(abs(upp-upp_pred),3)}")
    print(f"   eta o f - f' eta = {mp.nstr(abs(g1),3)}   Lemma1.2 resid={mp.nstr(abs(l12),3)}  shifted-2nd-deriv resid={mp.nstr(abs(l12d2b),3)}  WRONG-shift resid={mp.nstr(abs(l12d2),3)}")
