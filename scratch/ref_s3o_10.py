import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from ref_s3o_lib import *
mp.dps=80
def orbit_limit(q,a,x0,ymax=mpf(10)**40):
    L=Lfix(q,a); P=Phi(q,a); y=L+x0; et=x0; ep=mpf(1); n=0
    while y<ymax and n<40000:
        dP=(1-q)+q/y; z=Phi(q,y)/P
        etz=et*dP/P; ffz=P*q/(y**2*dP**2)
        ep=ep-ffz*etz; y,et=z,etz; n+=1
    return ep
print("=== J. wobble amplitude of the asymptotic eta'; does m=inf eta' stay > 0 ? ===")
print("  (q,a)      e_q      lam      kappa    m_claimed   min R      max R     ampl/m")
for (qs,as_) in [('0.9','0.95'),('0.95','0.98'),('0.99','0.995'),('0.99','0.9'),('0.95','0.8'),
                 ('0.9','0.7'),('0.99','0.999'),('0.999','0.9995')]:
    q,a=mpf(qs),mpf(as_)
    if a<=e_q(q):  print(f"  ({qs},{as_}) a<=e_q={mp.nstr(e_q(q),6)} skip"); continue
    kap=Phi(q,a)/(1-q); lam=mult(q,a); m=log(kap)/log(lam)
    vals=[orbit_limit(q,a,mpf(10)**(-25)*exp(mpf(i)/16*(-log(lam)))) for i in range(16)]
    mn,mx=min(vals),max(vals)
    print(f"  ({qs},{as_}) {mp.nstr(e_q(q),6):8s} {mp.nstr(lam,5):8s} {mp.nstr(kap,5):8s} {mp.nstr(m,8):11s} {mp.nstr(mn,8):10s} {mp.nstr(mx,8):10s} {mp.nstr((mx-mn)/2/m,4)}")
