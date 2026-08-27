import sys, os
sys.path.insert(0, os.path.abspath('tests'))
from flint import arb, ctx
import certify_base_monotonicity as C

q,L,y0 = 0.5, 1.6, 1.05
ctx.prec = 800
ce = C.Cert(arb(q), arb(L)); D_ref = ce.enclose(arb(y0), 200)[0]
print("reference prec=800 n=200 used=",ce.n_used," D =", D_ref)
for prec in (53, 80, 128, 400):
    ctx.prec = prec
    for n in (30, 60, 120, 200, 400):
        ce = C.Cert(arb(q), arb(L))
        D = ce.enclose(arb(y0), n)[0]
        lo, hi = float(D.lower()), float(D.upper())
        try: ok = "OK" if C.arb.intersection(D, D_ref) is not None else "?"
        except Exception: ok = "*** DISJOINT FROM REFERENCE ***"
        print(f"  prec={prec:4d} n={n:4d} used={ce.n_used:4d} D=[{lo:.12g},{hi:.12g}] {ok}")
