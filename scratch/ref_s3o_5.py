import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from ref_s3o_lib import *
print("=== E. stability of eta'(y) at large y under tol / N / dps ===")
q,a=mpf('0.75'),mpf('0.9')
for dps in (30,60):
  mp.dps=dps
  for tol in ('1e-3','1e-5','1e-7'):
    for N in (18,26,34):
      Ev=E(q,a,tol=mpf(tol)); Ev.K=Koenigs(Ev.K.g,Ev.K.ginv,Ev.L,N=N); Ev.c=Ev.K.c; Ev.N=N
      L=Ev.L; m=log(Phi(q,a)/(1-q))/log(Ev.lm)
      vals=[Ev.etap(L+mpf(v)) for v in ('1e2','1e4','1e6')]
      print(f"  dps={dps} tol={tol} N={N}: eta'(L+1e2)={mp.nstr(vals[0],12)} (L+1e4)={mp.nstr(vals[1],12)} (L+1e6)={mp.nstr(vals[2],12)}  m={mp.nstr(m,10)}")
