import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from ref_s3o_lib import *
def orbit_limit(q,a,x0,ymax):
    L=Lfix(q,a); P=Phi(q,a); y=L+x0; et=x0; ep=mpf(1); n=0
    while y<ymax and n<200000:
        dP=(1-q)+q/y; z=Phi(q,y)/P
        etz=et*dP/P; ffz=P*q/(y**2*dP**2)
        ep=ep-ffz*etz; y,et=z,etz; n+=1
    return ep,n
print("=== K. robustness of the NEGATIVE inf eta' at (q,a)=(0.99,0.999) ===")
q,a=mpf('0.99'),mpf('0.999')
for dps in (60,120):
  mp.dps=dps
  for x0e in (-20,-30,-40):
    for ye in (30,60,100):
      lam=mult(q,a)
      vals=[orbit_limit(q,a,mpf(10)**x0e*exp(mpf(i)/24*(-log(lam))),mpf(10)**ye)[0] for i in range(24)]
      print(f"  dps={dps} x0=1e{x0e} ymax=1e{ye}: min={mp.nstr(min(vals),10)} max={mp.nstr(max(vals),10)} mean={mp.nstr(sum(vals)/24,10)}")
