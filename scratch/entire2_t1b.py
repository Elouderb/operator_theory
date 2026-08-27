"""T1b: kernel profile r(n)=|K_{3,n}|(2pi)^n/n! across the window, and M-stability."""
import sys, time
from flint import arb, ctx
sys.path.insert(0, '/home/ethos/Math/operator_theory/scratch')
from entire2_t1 import krow_exact
from math import factorial
ctx.prec = 400
tp = arb.pi()*2
for M in [60, 100, 160]:
    t0=time.time(); lam = krow_exact(3, M); el=time.time()-t0
    vals = []
    for n in range(M+1, 2*M+1):
        v = lam.get(n)
        if not v: continue
        c = arb(abs(v).numerator)/arb(abs(v).denominator)
        vals.append((n, float(c*tp**n/arb(factorial(n)))))
    print("M=%d [%.1fs] window %d..%d ; r(n)=|K|*(2pi)^n/n! at n=" % (M, el, M+1, 2*M))
    sel = [vals[0], vals[1], vals[len(vals)//8], vals[len(vals)//4], vals[len(vals)//2], vals[-len(vals)//4], vals[-2], vals[-1]]
    print("   " + "  ".join("n=%d:%.4g" % p for p in sel))
    sys.stdout.flush()
