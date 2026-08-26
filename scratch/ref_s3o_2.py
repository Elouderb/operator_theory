import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from test_third_strip import mp,mpf,K_of,f,finv,Phi,e_q,a_plus,Lfix,mult
from mpmath import log,exp,cos,sin,pi,sqrt,diff
mp.dps=30
def dpsi(K,y):
    z,n,prod=y,0,mpf(1)
    while abs(z-K.L)>K.tol and n<4000:
        prod*=diff(K.g,z); z=K.g(z); n+=1
    dser=sum(k*K.c[k]*(z-K.L)**(k-1) for k in range(1,K.N+1))
    return dser*prod/K.lm**n
def eta(K,y): return K.psi(y)/dpsi(K,y)
def etap(K,y): return diff(lambda t:eta(K,t),y)
print("=== B. Prop 3.4(2): is inf eta' really ln k/ln lam, is eta' monotone, is m in (0,1)? ===")
print(" q     a      lam      kappa    m=lnk/lnl  eta'(L+d) for d=1e-3,1,10,1e3,1e5,1e7   min(eta')")
for (qs,as_) in [('0.5','0.8'),('0.25','0.9'),('0.75','0.9'),('0.5','0.72'),('0.9','0.95'),('0.1','0.5'),('0.5','0.55'),('0.05','0.3')]:
    q,a=mpf(qs),mpf(as_)
    if a<=e_q(q): print(f"  {qs} {as_}: a<=e_q, skip"); continue
    K=K_of(q,a); l=log(K.lm); kap=Phi(q,a)/(1-q); m=log(kap)/l
    vals=[]
    for d in ['1e-3','0.1','1','10','1e3','1e5','1e7']:
        try: vals.append(etap(K,K.L+mpf(d)))
        except Exception as ex: vals.append(mpf('nan'))
    # fine scan for the true infimum
    grid=[K.L+mpf(10)**(mpf(k)/4) for k in range(-16,33)]
    ev=[etap(K,y) for y in grid]
    print(f" {qs:5s} {as_:5s} {mp.nstr(K.lm,5):8s} {mp.nstr(kap,5):8s} {mp.nstr(m,6):10s} "+
          " ".join(mp.nstr(v,5) for v in vals)+f"   min={mp.nstr(min(ev),8)}  mono_dec={all(ev[i]>=ev[i+1] for i in range(len(ev)-1))}  kappa>lam={kap>K.lm}")
