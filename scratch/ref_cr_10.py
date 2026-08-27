"""Referee check 10: attack 'exactly two C^2 points' outside (0,60]^2 (log grid, wide range);
plus Thm 2.8(3)/Rem 4.8 loop about q=1 from the W_-1 sheet."""
from mpmath import mp, mpf, mpc, log, exp, pi, e, findroot, fabs, lambertw
mp.dps = 30
def Lu(a,b): p=a*b; return p*(p-a-b)
def Rv(a,b): return (b-1)*log(a)-log(b)
def H(a,b):
    p=a*b; lam=Rv(a,b); return [Lu(a,b)-lam, lam+2*(p-1)**2]
import itertools
print("== wide log-grid search for solutions of {Lu=Rv, lam=-2(p-1)^2} ==")
sols=[]
N=110
las=[mpf(10)**(mpf(-6)+mpf(12)*i/(N-1)) for i in range(N)]
def near(s,tol=mpf('1e-12')):
    for (x,y) in sols:
        if fabs(x-s[0])<tol and fabs(y-s[1])<tol: return True
    return False
tried=0
for a0 in las[::2]:
    for b0 in las[::2]:
        tried+=1
        try:
            r=findroot(lambda a,b: H(a,b),(a0,b0),tol=mpf('1e-40'),maxsteps=60)
            a,b=r[0],r[1]
            if a.imag!=0 or b.imag!=0: continue
            a,b=mpf(a.real) if hasattr(a,'real') else a, mpf(b.real) if hasattr(b,'real') else b
            if a<=0 or b<=0: continue
            h=H(a,b)
            if max(fabs(h[0]),fabs(h[1]))<mpf('1e-25') and not near((a,b)):
                sols.append((a,b))
        except Exception: pass
print(f"  starts tried: {tried}, distinct solutions found:")
for (a,b) in sorted(sols): print(f"    a={mp.nstr(a,15)}  b={mp.nstr(b,15)}  p={mp.nstr(a*b,10)}  Lu={mp.nstr(Lu(a,b),10)}")
# also the lam=0 family for completeness
print("  (lam=0 branch gives (2,2); check: )", mp.nstr(Lu(mpf(2),mpf(2)),3), mp.nstr(Rv(mpf(2),mpf(2)),3))

print("\n== Rem 4.8 / Thm 2.8(3): loop |q-1|=0.20 starting on the W_-1 sheet, (a,b)=(2,3) ==")
def al(q): return (1-q)/q
def zA(q,a,b): A=al(q); return A*mpf(a)*b*exp(A*(mpf(a)+b))
def rhsA(q,a,b): A=al(q); return A*(mpf(a)+b)+log(mpc(mpf(a)*b))
a,b=2,3
for k0 in (-1,1,2,-3):
    rho=mpf('0.20'); q=1+rho
    y=lambertw(zA(q,a,b),k0)/al(q); y0=y
    N=4000
    for n in range(1,N+1):
        q=1+rho*exp(mpc(0,1)*2*pi*mpf(n)/N)
        y=findroot(lambda t: al(q)*t+log(t)-rhsA(q,a,b), y)
    q=1+rho; A=al(q); z=zA(q,a,b)
    cand=sorted(range(-15,16), key=lambda k: fabs(lambertw(z,k)/A-y))
    print(f"  start k={k0:3d} y0={mp.nstr(y0,8)} -> end k={cand[0]:3d} (res {mp.nstr(fabs(lambertw(z,cand[0])/A-y),3)}), y={mp.nstr(y,8)}")
