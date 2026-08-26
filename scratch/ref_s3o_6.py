import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from ref_s3o_lib import *
mp.dps=40
print("=== F. eta' along the BACKWARD orbit (exact recursion, no long forward orbits) ===")
print("    eta'(f^{-1}z) = eta'(z) - (f''/f')(f^{-1}z)*eta(f^{-1}z)  <- strictly decreasing as y grows")
for (qs,as_) in [('0.5','0.8'),('0.75','0.9'),('0.25','0.9'),('0.5','0.72'),('0.9','0.95')]:
    q,a=mpf(qs),mpf(as_); Ev=E(q,a); L=Ev.L
    m=log(Phi(q,a)/(1-q))/log(Ev.lm)
    y=L+mpf('0.001'); et=Ev.eta(y); ep=Ev.etap(y)
    out=[]; mono=True; prev=ep
    for n in range(1,200):
        z=finv(q,a,y)          # exact inverse
        etz=et/fp(q,a,z)       # eta(z)=eta(y)/f'(z) since eta(f(z))=f'(z)eta(z)
        epz=ep-(fpp(q,a,z)/fp(q,a,z))*etz
        y,et,ep=z,etz,epz
        if ep>prev: mono=False
        prev=ep
        if n in (5,10,20,40,80,150,199): out.append((n,mp.nstr(y,4),mp.nstr(ep,12)))
    print(f" ({qs},{as_}) m=lnk/lnl={mp.nstr(m,12)}  strictly_dec_along_orbit={mono}")
    for n,yy,ee in out: print(f"    n={n:4d} y={yy:12s} eta'={ee}")
