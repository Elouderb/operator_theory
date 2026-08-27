"""Pure loop about q=1 (radius 0.05 excludes q_0=1.11385 for (2,3)); jump-guarded tracking."""
from mpmath import mp, mpf, mpc, lambertw, log, exp, pi, e, findroot, fabs
mp.dps = 30
def al(q): return (1-q)/q
def zA(q,a,b): A=al(q); return A*mpf(a)*b*exp(A*(mpf(a)+b))
def rhsA(q,a,b): A=al(q); return A*(mpf(a)+b)+log(mpc(mpf(a)*b))
def run(a,b,rho,k0,N):
    q=1+rho; y=lambertw(zA(q,a,b),k0)/al(q); y0=y; maxjump=mpf(0)
    for n in range(1,N+1):
        q=1+rho*exp(mpc(0,1)*2*pi*mpf(n)/N)
        yn=findroot(lambda t: al(q)*t+log(t)-rhsA(q,a,b), y)
        maxjump=max(maxjump, fabs(yn-y)); y=yn
    q=1+rho; A=al(q); z=zA(q,a,b)
    cand=sorted(range(-25,26), key=lambda k: fabs(lambertw(z,k)/A-y))
    return y0,y,cand[0],fabs(lambertw(z,cand[0])/A-y),maxjump
a,b=2,3
for rho in ['0.05','0.20']:
    print(f"-- (2,3), |q-1|={rho} (branch point q_0=1.113850 is {'OUTSIDE' if mpf(rho)<mpf('0.11385') else 'INSIDE'}) --")
    for k0 in (0,-1,1,2,-2,3):
        y0,y,kend,res,mj=run(a,b,mpf(rho),k0,12000)
        print(f"   k0={k0:3d} |y0|={mp.nstr(fabs(y0),8)} -> k_end={kend:3d} res={mp.nstr(res,3)} shift={kend-k0:+d} maxstep={mp.nstr(mj,3)}")
