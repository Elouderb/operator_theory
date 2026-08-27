import sys, time
sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from ref_e2_2 import krow, prof_upper
from flint import arb, ctx
best=(0,None)
res=[]
for M in range(4, 221):
    lam=krow(3,M)
    r,n=prof_upper(lam,M,200)
    hi=float(r.upper())
    res.append((hi,M,n-M))
    if hi>best[0]: best=(hi,M,n-M)
res.sort(reverse=True)
print("top 12 (max_n r^(M)(n), M, argmax n-M):")
for h,M,d in res[:12]: print("   %10.4f  M=%3d  n-M=%d"%(h,M,d))
print("GLOBAL MAX over M=4..220:", best)
print("count of M with r>933:", sum(1 for h,M,d in res if h>933))
