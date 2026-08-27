import sys
sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from ref_e2_2 import krow, prof_upper
rows=[]
for M in list(range(255,276))+list(range(305,326))+list(range(355,376)):
    r,n=prof_upper(krow(3,M),M,200); rows.append((float(r.upper()),M,n-M))
rows.sort(reverse=True)
for h,M,d in rows[:10]: print("   %10.4f  M=%3d  n-M=%d"%(h,M,d))
