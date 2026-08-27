"""(10,10): does a loop about both simple branch points still return, though Thm 4.5's hypothesis fails?"""
from mpmath import mp, mpf, mpc, lambertw, log, exp, pi, e, findroot, fabs
mp.dps = 30
def al(q): return (1-q)/q
def zA(q,a,b): A=al(q); return A*mpf(a)*b*exp(A*(mpf(a)+b))
def rhsA(q,a,b): A=al(q); return A*(mpf(a)+b)+log(mpc(mpf(a)*b))
def bp(a,b,k):
    s=mpf(a)+b;p=mpf(a)*b; return s/(s+lambertw(-s/(e*p),k))
a,b=10,10
c0,c1=bp(a,b,0).real,bp(a,b,-1).real
print("q0,q-1 =", mp.nstr(c0,10), mp.nstr(c1,10))
def rect(x0,x1,h,n):
    pts=[]
    for j in range(n): pts.append(mpc(x0+(x1-x0)*mpf(j)/n,-h))
    for j in range(n): pts.append(mpc(x1,-h+2*h*mpf(j)/n))
    for j in range(n): pts.append(mpc(x1-(x1-x0)*mpf(j)/n,h))
    for j in range(n): pts.append(mpc(x0,h-2*h*mpf(j)/n))
    pts.append(pts[0]); return pts
for (x0,x1,h,n) in [(mpf('1.0015'),mpf('1.35'),mpf('0.05'),3000)]:
    pts=rect(x0,x1,h,n)
    q=pts[0]; y=lambertw(zA(q,a,b),0)/al(q); y0=y; bad=False
    try:
        for q in pts[1:]:
            y=findroot(lambda t: al(q)*t+log(t)-rhsA(q,a,b), y)
    except Exception as ex:
        bad=True; print("  FAILED:",ex)
    if not bad:
        print(f"  rect [{x0},{x1}]x[+-{h}] start y0={mp.nstr(y0,10)} end {mp.nstr(y,10)}  |D|={mp.nstr(fabs(y-y0),3)}")
    # winding number of z_A o gamma about -1/e
    tot=mpf(0); prev=None
    for q in pts:
        v=zA(q,a,b)+1/e
        th=mp.atan2(v.imag,v.real)
        if prev is not None:
            d=th-prev
            while d>pi: d-=2*pi
            while d<-pi: d+=2*pi
            tot+=d
        prev=th
    print("  winding n(z_A o gamma, -1/e) =", mp.nstr(tot/(2*pi),6))
