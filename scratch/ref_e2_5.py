import sys
sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from ref_e2_2 import krow
from flint import arb, ctx
from math import factorial
ctx.prec=300; tp=arb.pi()*2
for M in [100,201,215]:
    lam=krow(3,M)
    sgn=[]; prof=[]
    for n in range(M+1,2*M-1):
        v=lam.get(n)
        if v is None or v==0: sgn.append(0); continue
        sgn.append(1 if v>0 else -1)
        if n-M<=12: prof.append(round(float(arb(abs(v).numerator)/arb(abs(v).denominator)*tp**n/arb(factorial(n))),1))
    alt=all(sgn[i]*sgn[i+1]==-1 for i in range(len(sgn)-1))
    # r at n-M=25,30
    def r(n):
        v=lam.get(n)
        return float(arb(abs(v).numerator)/arb(abs(v).denominator)*tp**n/arb(factorial(n))) if v else 0.0
    print("M=%d strict period-2 alternation over full support: %s ; first sign %+d"%(M,alt,sgn[0]))
    print("   r(n-M=1..12):",prof)
    print("   r at n-M=20,25,30:", "%.3e %.3e %.3e"%(r(M+20),r(M+25),r(M+30)))
