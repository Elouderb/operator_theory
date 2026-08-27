"""Track W = alpha*y directly (W e^W = z_A) around loops; well-conditioned near q=1."""
from mpmath import mp, mpf, mpc, lambertw, log, exp, pi, e, findroot, fabs
mp.dps = 30
def al(q): return (1-q)/q
def zA(q,a,b): A=al(q); return A*mpf(a)*b*exp(A*(mpf(a)+b))
def run(a,b,center,rho,k0,N):
    q=center+rho; W=lambertw(zA(q,a,b),k0); W0=W; mj=mpf(0)
    for n in range(1,N+1):
        q=center+rho*exp(mpc(0,1)*2*pi*mpf(n)/N)
        z=zA(q,a,b)
        Wn=findroot(lambda t: t*exp(t)-z, W)
        mj=max(mj,fabs(Wn-W)); W=Wn
    q=center+rho; z=zA(q,a,b)
    cand=sorted(range(-25,26), key=lambda k: fabs(lambertw(z,k)-W))
    return W0,W,cand[0],fabs(lambertw(z,cand[0])-W),mj
a,b=2,3
for (cen,rho,tag) in [(mpf(1),mpf('0.05'),'pure q=1 loop (q_0=1.11385 outside)'),
                      (mpf(1),mpf('0.20'),'q=1 AND q_0 both inside')]:
    print(f"-- (2,3), centre {cen}, rho={rho}: {tag}")
    for k0 in (0,-1,1,2,-2,3,-3):
        try:
            W0,W,kend,res,mj=run(a,b,cen,rho,k0,8000)
            print(f"   k0={k0:3d} -> k_end={kend:3d} res={mp.nstr(res,3)} shift={kend-k0:+d} maxstep={mp.nstr(mj,3)}")
        except Exception as ex:
            print(f"   k0={k0:3d} FAILED {str(ex)[:50]}")
