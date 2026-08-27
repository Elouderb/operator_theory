import sys, time, os
sys.path.insert(0, os.path.abspath('tests'))
from flint import arb, ctx
ctx.prec = 400
import certify_base_monotonicity as C

# instrument: record whether the truncation loop ever exits early (used < n)
STAT = {}
_orig = C.Cert.enclose
def enclose(self, y0, n):
    r = _orig(self, y0, n)
    STAT['n'] = n
    STAT['min_used'] = min(STAT.get('min_used', 10**9), self.n_used)
    return r
C.Cert.enclose = enclose

rows = [(0.9,1.2,1.1454256,0.278519,28,31,4,0.91796),
        (0.7,1.3,1.1482838,0.526289,45,31,4,0.75486),
        (0.5,1.2,1.0773916,0.628328,59,15,3,0.70274),
        (0.9,1.6,1.2977919,0.550003,48,91,6,0.70959)]
for q,L,a_doc,lam_doc,n_doc,bx_doc,dp_doc,minD_doc in rows:
    STAT.clear()
    ce = C.Cert(arb(q), arb(L)); n = C.n_for(ce.lam)
    a = C.PHIinv(arb(q), ce.Pha)
    t=time.time()
    ok,bx,worst,dep = C.certify_orbit(arb(q), arb(L), 0.7)
    w = float(worst) if worst is not None else float('nan')
    print(f"q={q} L={L} lam={float(ce.lam):.6f}/{lam_doc} a={float(a):.7f}/{a_doc} "
          f"n={n}/{n_doc} ok={ok} boxes={bx}/{bx_doc} depth={dep}/{dp_doc} "
          f"minD={w:.5f}/{minD_doc} {time.time()-t:.1f}s min_used={STAT.get('min_used')}")
