from mpmath import mp, mpf, mpc, lambertw, log, exp, pi, e, findroot, fabs
mp.dps = 30
def al(q): return (1-q)/q
def zA(q,a,b): A=al(q); return A*mpf(a)*b*exp(A*(mpf(a)+b))
def rhsA(q,a,b): A=al(q); return A*(mpf(a)+b)+log(mpc(mpf(a)*b))
def bp(a,b,k):
    s=mpf(a)+b;p=mpf(a)*b; return s/(s+lambertw(-s/(e*p),k))
def track_circ(a,b,c,rho,k0,N=1600):
    q=c+rho; y=lambertw(zA(q,a,b),k0)/al(q); y0=y
    for n in range(1,N+1):
        q=c+rho*exp(mpc(0,1)*2*pi*mpf(n)/N)
        y=findroot(lambda t: al(q)*t+log(t)-rhsA(q,a,b), y)
    return y0,y
print("== (2,3) radii search to match the file's 5.49-3.47i / 1.757->3.780 ==")
for rho in ['0.08','0.085','0.09']:
    for k in (0,-1):
        c=bp(2,3,k); y0,y1=track_circ(2,3,c,mpf(rho),0)
        print(f"  rho={rho} about q_{k}: {mp.nstr(y0,7)} -> {mp.nstr(y1,7)}")
print("\n== Thm 4.5 hypothesis region U={|z_A+1/e|<1/e}: is the segment [q_0,q_-1] inside? ==")
for (a,b) in [(2,3),(2,5),(1.5,4),(1.7,4.1),(10,10)]:
    c0,c1=bp(a,b,0).real,bp(a,b,-1).real
    mx=0; arg=None
    for j in range(401):
        q=mpf(c0)+(mpf(c1)-mpf(c0))*mpf(j)/400
        v=fabs(zA(q,a,b)+1/e)
        if v>mx: mx,arg=v,q
    print(f"  ({a},{b}) q0={mp.nstr(c0,7)} q-1={mp.nstr(c1,7)}  max|z_A+1/e| on the segment = {mp.nstr(mx,5)} at q={mp.nstr(arg,6)}   (<1/e = {mx<1/e})")
