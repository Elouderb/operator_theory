import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from ref_s3o_lib import *
mp.dps=80
def orbit_limit(q,a,x0,ymax=mpf(10)**40):
    L=Lfix(q,a); P=Phi(q,a); y=L+x0; et=x0; ep=mpf(1); n=0
    while y<ymax and n<20000:
        dP=(1-q)+q/y
        z=Phi(q,y)/P
        etz=et*dP/P                      # eta(z)=eta(y)/f'(z), f'(z)=P/Phi'(y)
        ffz=P*q/(y**2*dP**2)             # (f''/f')(z)
        ep=ep-ffz*etz; y,et=z,etz; n+=1
    return ep,n
print("=== I. Does eta'(y) converge as y->inf, or oscillate?  Sweep the starting phase. ===")
for (qs,as_) in [('0.9','0.95'),('0.75','0.9'),('0.5','0.8'),('0.25','0.9')]:
    q,a=mpf(qs),mpf(as_); kap=Phi(q,a)/(1-q); m=log(kap)/log(mult(q,a))
    lam=mult(q,a)
    vals=[]
    for i in range(12):                  # sweep x0 over one factor of lambda (one full phase period)
        x0=mpf(10)**(-20)*exp(mpf(i)/12*(-log(lam)))
        ep,n=orbit_limit(q,a,x0); vals.append(ep)
    print(f" ({qs},{as_}) m={mp.nstr(m,12)}  limits over one phase period:")
    print("     "+"  ".join(mp.nstr(v,10) for v in vals[:6]))
    print("     "+"  ".join(mp.nstr(v,10) for v in vals[6:]))
    print(f"     spread={mp.nstr(max(vals)-min(vals),4)}  mean={mp.nstr(sum(vals)/len(vals),10)}  vs m={mp.nstr(m,10)}  min-m={mp.nstr(min(vals)-m,4)}")
