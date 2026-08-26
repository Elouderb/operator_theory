import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from ref_s3o_lib import *
mp.dps=60
def limit_etap(q,a,x0,nsteps=600,report=()):
    """Series-free: start at L+x0 with eta=x0+O(x0^2), eta'=1+O(x0); iterate f^{-1} outward."""
    L=Lfix(q,a); y=L+x0; et=x0; ep=mpf(1); out=[]
    for n in range(1,nsteps+1):
        z=finv(q,a,y); etz=et/fp(q,a,z); epz=ep-(fpp(q,a,z)/fp(q,a,z))*etz
        y,et,ep=z,etz,epz
        if n in report: out.append((n,y,ep))
        if abs(y)>mpf(10)**40: break
    return y,ep,out
print("=== G. series-free limit of eta' as y->inf  (a<1) ===")
for (qs,as_) in [('0.5','0.8'),('0.75','0.9'),('0.25','0.9'),('0.5','0.72'),('0.9','0.95'),('0.1','0.5')]:
    q,a=mpf(qs),mpf(as_); kap=Phi(q,a)/(1-q); m=log(kap)/log(mult(q,a))
    r=[]
    for x0 in ('1e-8','1e-11','1e-14'):
        y,ep,_=limit_etap(q,a,mpf(x0)); r.append(ep)
    print(f" ({qs},{as_}) m=lnk/lnl={mp.nstr(m,12)}   lim eta' from x0=1e-8/1e-11/1e-14: "
          +" ".join(mp.nstr(v,12) for v in r)+f"   rel.diff={mp.nstr(abs(r[-1]-m)/m,3)}")
print()
print("=== H. same machinery for a>1 on (0,L): Theorem 3.1 says eta'>1 ===")
for (qs,as_) in [('0.5','1.15'),('0.75','1.2'),('0.25','1.05'),('0.5','1.18')]:
    q,a=mpf(qs),mpf(as_); L=Lfix(q,a)
    y=L-mpf('1e-12'); et=-mpf('1e-12'); ep=mpf(1); mn=ep; ys=[]
    for n in range(1,4000):
        z=finv(q,a,y)
        if z<=0: break
        etz=et/fp(q,a,z); epz=ep-(fpp(q,a,z)/fp(q,a,z))*etz
        y,et,ep=z,etz,epz
        if ep<mn: mn=ep
        if n%400==0 or z<mpf('1e-6'): ys.append((n,z,ep))
        if z<mpf('1e-9'): break
    print(f" ({qs},{as_}) L={mp.nstr(L,8)} backward orbit to y={mp.nstr(y,4)}: eta' min={mp.nstr(mn,10)} final={mp.nstr(ep,10)} monotone_increasing_as_y_decreases={mn>=1}")
