import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from ref_s3o_lib import *
mp.dps=60
def back(q,a,x0,nmax=4000,ymax=mpf(10)**60,ymin=None):
    """Backward orbit with NO evaluation of f at large arguments:
       z=f^{-1}(y)=Phi(y)/Phi(a); f'(z)=Phi(a)/Phi'(y); (f''/f')(z)=Phi(a) q /(y^2 Phi'(y)^2)."""
    L=Lfix(q,a); P=Phi(q,a); y=L+x0; et=x0; ep=mpf(1); n=0; mn=ep
    while n<nmax:
        dP=(1-q)+q/y
        z=Phi(q,y)/P; fpz=P/dP; ffz=P*q/(y**2*dP**2)
        etz=et/fpz; epz=ep-ffz*etz
        y,et,ep=z,etz,epz; n+=1
        if ep<mn: mn=ep
        if ymin is None and y>ymax: break
        if ymin is not None and y<ymin: break
    return y,et,ep,mn,n
print("=== G'. STABLE series-free limit of eta' as y->inf (a<1); f never evaluated at large y ===")
print("  (q,a)        m=ln k/ln l        lim eta' [x0=1e-8 / 1e-12 / 1e-16]                 rel dev")
for (qs,as_) in [('0.5','0.8'),('0.75','0.9'),('0.25','0.9'),('0.5','0.72'),('0.9','0.95'),('0.1','0.5'),('0.5','0.9'),('0.5','0.6')]:
    q,a=mpf(qs),mpf(as_)
    if a<=e_q(q): print(f"  ({qs},{as_}) a<=e_q skip"); continue
    kap=Phi(q,a)/(1-q); m=log(kap)/log(mult(q,a)); r=[]
    for x0 in ('1e-8','1e-12','1e-16'):
        y,et,ep,mn,n=back(q,a,mpf(x0)); r.append(ep)
    print(f"  ({qs},{as_}) {mp.nstr(m,12):16s} "+" ".join(mp.nstr(v,12) for v in r)+
          f"   dev={mp.nstr(abs(r[-1]-m)/m,3)}")
