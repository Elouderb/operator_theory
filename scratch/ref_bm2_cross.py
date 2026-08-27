import sys, os
sys.path.insert(0, os.path.abspath('.')); sys.path.insert(0, os.path.abspath('tests'))
from mpmath import mp, mpf, log, exp, findroot, lambertw
mp.dps = 80
exec(open('scratch/ref_bm2_num.py').read().split('# --- (a)')[0])
src=open('scratch/ref_bm2_num.py').read()
exec(src[src.index('def L_of'):src.index('def Binf')])
def orbit(q,L,s,n):
    _,_,tau,ss,lam = setup(q,L); out=[]; sk=mpf(s)
    for k in range(n):
        y=PHIinv(q,exp(sk)); p,q2,q3=Qderivs_closed(mpf(q),y); out.append((sk,p,q2,q3)); sk=log(y)+tau
    out.append((sk,None,None,None)); return out,ss,lam
def v_lim(q,L,s):
    lam0=setup(q,L)[4]; n=min(6000,int(50*2.302585/(-float(log(lam0))))+5)
    ob,ss,lam=orbit(q,L,s,n); Pi=mpf(1)
    for k in range(n): Pi*=ob[k][1]
    return log(lam)*(ob[n][0]-ss)/Pi
from flint import arb, ctx
import certify_base_monotonicity as C
print("independent mpmath D (central diff in tau)  vs  arb enclosure from certify_base_monotonicity:")
for q,L,y0 in [(0.5,1.6,1.05),(0.9,1.2,1.0),(0.7,1.3,1.1),(0.5,1.2,1.0),(1.0,2.0,1.05),(1.0,2.0,1.3),(0.3,1.2,1.02)]:
    qq,LL,tau,ss,lam = setup(q,L); s = log(PHI(mpf(q),mpf(y0)))
    n = min(4000,int(40*2.302585/(-float(log(lam))))+5)
    dl = mpf(10)**-30
    Dnum = (v_tau(q,tau+dl,s,n)-v_tau(q,tau-dl,s,n))/(2*dl)
    ctx.prec = 400
    ce = C.Cert(arb(q), arb(L), one=(q==1.0))
    D = ce.enclose(arb(y0), C.n_for(ce.lam))[0]
    from mpmath import nstr
    Db = arb(nstr(Dnum, 45))
    ins = D.overlaps(Db)
    print(f"  q={q} L={L} y0={y0}: Dnum={nstr(Dnum,22)} arb={D.str(22)} contains={ins}")

print("\ntail-bound stress: enclosure at very small n must still contain the true D")
for q,L,y0 in [(0.5,1.6,1.05),(0.9,1.2,1.0),(1.0,2.0,1.3)]:
    qq,LL,tau,ss,lam = setup(q,L); s = log(PHI(mpf(q),mpf(y0)))
    nn = min(4000,int(40*2.302585/(-float(log(lam))))+5); dl = mpf(10)**-30
    Dnum = (v_tau(q,tau+dl,s,nn)-v_tau(q,tau-dl,s,nn))/(2*dl)
    from mpmath import nstr
    Db = arb(nstr(Dnum,45)); row=[]
    for n in (2,3,5,8,12,20):
        ctx.prec = 400
        ce = C.Cert(arb(q), arb(L), one=(q==1.0))
        D = ce.enclose(arb(y0), n)[0]
        row.append(f"n={n}:{'OK' if D.overlaps(Db) else 'FAIL'}/rad={float(D.rad()):.2g}")
    print(f"  q={q} L={L} y0={y0} D={float(Dnum):.10g}: " + "  ".join(row))
