import sys, time, os
sys.path.insert(0, os.path.abspath('tests'))
from flint import arb, ctx
ctx.prec = 400
import certify_base_monotonicity as C
STAT={}
_o=C.Cert.enclose
def enc(self,y0,n):
    r=_o(self,y0,n); STAT['min_used']=min(STAT.get('min_used',10**9),self.n_used); return r
C.Cert.enclose=enc

# classical: q=1, L=2 -> a=sqrt2 ; and q=1, L=2.4
for q,L,a_doc,minD_doc,bx_doc,dp_doc in [(1.0,2.0,1.4142136,0.70945,211,8),(1.0,1.5,1.3103707,0.80148,75,6)]:
    STAT.clear()
    ce=C.Cert(arb(q),arb(L),one=True); a=C.PHIinv(arb(q),ce.Pha,one=True)
    t=time.time(); ok,bx,worst,dep=C.certify_orbit(arb(q),arb(L),0.7,one=True,y_start=1.05)
    print(f"q=1 L={L} a={float(a):.7f}/{a_doc} lam={float(ce.lam):.6f} ok={ok} boxes={bx}/{bx_doc} "
          f"depth={dep}/{dp_doc} minD={float(worst):.5f}/{minD_doc} {time.time()-t:.1f}s min_used={STAT.get('min_used')} n={C.n_for(ce.lam)}")

t=time.time(); print('reduced Qbracket', C.certify_Qbracket(0.05,1,1.05,2.71), f"{time.time()-t:.1f}s")
