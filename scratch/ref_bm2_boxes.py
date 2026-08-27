import sys, os
sys.path.insert(0, os.path.abspath('tests'))
from flint import arb, ctx; ctx.prec = 400
import certify_base_monotonicity as C
print("orbit-direction cost (q=0.5,L=1.8), y0 = 1.05 +/- r:")
ce = C.Cert(arb(0.5), arb(1.8)); n = C.n_for(ce.lam)
for r in (1.3e-3, 6.6e-4, 3.3e-4, 1.7e-4):
    D = ce.enclose(arb(1.05, r), n)[0]
    print(f"   r={r:.1e}  radius(D)={float(D.rad()):.2g}   ratio={float(D.rad())/r:.3g}")
print("parameter-direction cost (q=0.7,L=1.5), (q,L) box of radius eta, y0=1.05 exact:")
for eta in (0.0, 1e-4, 1e-3):
    ce2 = C.Cert(arb(0.7, eta), arb(1.5, eta)); n2 = C.n_for(ce2.lam)
    D = ce2.enclose(arb(1.05), n2)[0]
    print(f"   eta={eta:.0e}  radius(D)={float(D.rad()):.3g}  n={n2}")
