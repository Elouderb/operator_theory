"""Independent reproduction: kernel from (E_k) directly, certified sums with arb."""
import sys, time
from fractions import Fraction as Fr
from math import comb, factorial
from flint import arb, ctx

def krow(j, M):
    """Eliminate n=j..M from (E_{n-1}) solved for c_n; exact rationals."""
    lam = {j: Fr(1)}
    for n in range(j, M+1):
        a = lam.pop(n, None)
        if a is None or a == 0: continue
        for m in range(2, n):
            # (E_{n-1}): n(n-1)c_n = sum_{m=2}^{n-1}(-1)^m(n-1+m)C(n-1,m)c_{n-1+m}
            co = Fr((-1)**m*(n-1+m)*comb(n-1,m), n*(n-1))
            lam[n-1+m] = lam.get(n-1+m, Fr(0)) + a*co
    return lam

def enclose(lam, M, t, prec):
    ctx.prec = prec
    s = arb(0)
    for n in range(M+1, 2*M+1):
        v = lam.get(n)
        if not v: continue
        s += (arb(abs(v).numerator)/arb(abs(v).denominator))*t**n/arb(factorial(n))
    return s

def prof_upper(lam, M, prec):
    ctx.prec = prec; tp = arb.pi()*2
    best=(arb(0),None)
    for n in range(M+1,2*M+1):
        v=lam.get(n)
        if not v: continue
        r=(arb(abs(v).numerator)/arb(abs(v).denominator))*tp**n/arb(factorial(n))
        if r.upper() > best[0].upper(): best=(r,n)
    return best

if __name__=="__main__":
    for M in [int(a) for a in sys.argv[1:]]:
        t0=time.time(); lam=krow(3,M); tk=time.time()-t0
        ctx.prec=600; tp=arb.pi()*2
        f4=enclose(lam,M,arb(4),600)**(arb(1)/M)
        fp=enclose(lam,M,tp,600)**(arb(1)/M)
        r,n=prof_upper(lam,M,600)
        supp=[n for n in range(M+1,2*M+1) if lam.get(n)]
        print("M=%d kernel %.1fs supp=[%d,%d] f4=%s f2pi=%s maxr<=%s at n-M=%d"%(
            M,tk,min(supp),max(supp),f4.str(10,radius=True),fp.str(10,radius=True),
            r.upper().str(8),n-M))
        sys.stdout.flush()
