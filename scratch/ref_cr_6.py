"""Referee check 6: loops about BOTH simple branch points (rectangular, avoiding q=1);
Thm 4.5 hypothesis |z_A+1/e|<1/e on such a region; M-monodromy incl. the b<1 branch of {a^b=ab}."""
from mpmath import mp, mpf, mpc, lambertw, log, exp, pi, e, findroot, fabs
mp.dps = 30
def al(q): return (1-q)/q
def zA(q,a,b): A=al(q); return A*mpf(a)*b*exp(A*(mpf(a)+b))
def zM(q,a,b): A=al(q); return A*mpf(a)**b*exp(A*mpf(a)*b)
def rhsA(q,a,b): A=al(q); return A*(mpf(a)+b)+log(mpc(mpf(a)*b))
def rhsM(q,a,b): A=al(q); return A*mpf(a)*b+b*log(mpc(mpf(a)))
def bp(a,b,k,kind='A'):
    if kind=='A':
        s=mpf(a)+b;p=mpf(a)*b; return s/(s+lambertw(-s/(e*p),k))
    P=mpf(a)*b; return P/(P+lambertw(-P/(e*mpf(a)**b),k))
def rect_pts(x0,x1,y0,y1,n):
    pts=[]
    for j in range(n): pts.append(mpc(x0+(x1-x0)*mpf(j)/n, y0))
    for j in range(n): pts.append(mpc(x1, y0+(y1-y0)*mpf(j)/n))
    for j in range(n): pts.append(mpc(x1-(x1-x0)*mpf(j)/n, y1))
    for j in range(n): pts.append(mpc(x0, y1-(y1-y0)*mpf(j)/n))
    pts.append(pts[0]); return pts
def track_path(a,b,pts,k0,kind='A'):
    R=rhsA if kind=='A' else rhsM; Z=zA if kind=='A' else zM
    y=lambertw(Z(pts[0],a,b),k0)/al(pts[0]); y0=y
    for q in pts[1:]:
        y=findroot(lambda t: al(q)*t+log(t)-R(q,a,b), y)
    return y0,y

print("== loops about BOTH simple branch points (rectangle avoiding q=1) ==")
for (a,b) in [(2,3),(2,5),(1.5,4),(1.7,4.1)]:
    c0,c1=bp(a,b,0,'A'),bp(a,b,-1,'A')
    x0=float(min(c0.real,1)+ (c0.real-1)*0.5) if c0.real>1 else None
    x0=(1+float(c0.real))/2; x1=float(c1.real)+0.12; h=0.14
    pts=rect_pts(mpf(x0),mpf(x1),mpf(-h),mpf(h),400)
    y0,y1=track_path(a,b,pts,0)
    # Thm 4.5 hypothesis on the rectangle boundary and interior grid
    worst=0
    for q in pts[::7]: worst=max(worst, fabs(zA(q,a,b)+1/e))
    gi=0
    for i in range(21):
        for j in range(21):
            q=mpc(mpf(x0)+(mpf(x1)-mpf(x0))*i/20, -h+2*h*mpf(j)/20)
            gi=max(gi, fabs(zA(q,a,b)+1/e))
    print(f"  ({a},{b}) rect [{x0:.4f},{x1:.4f}]x[+-{h}] q0={mp.nstr(c0,7)} q-1={mp.nstr(c1,7)}")
    print(f"      |D| = {mp.nstr(fabs(y1-y0),3)}   max|z_A+1/e| on bdry={mp.nstr(worst,4)}, on grid={mp.nstr(gi,4)}  (Thm 4.5 needs < 1/e={mp.nstr(1/e,4)})")

print("\n== reproduce the file's table entries for (2,3) at radius 0.10 ==")
def track_circ(a,b,c,rho,k0,N=1600,kind='A'):
    R=rhsA if kind=='A' else rhsM; Z=zA if kind=='A' else zM
    q=c+rho; y=lambertw(Z(q,a,b),k0)/al(q); y0=y
    for n in range(1,N+1):
        q=c+rho*exp(mpc(0,1)*2*pi*mpf(n)/N)
        y=findroot(lambda t: al(q)*t+log(t)-R(q,a,b), y)
    return y0,y
for rho in ['0.10','0.05','0.02']:
    for k in (0,-1):
        c=bp(2,3,k,'A'); y0,y1=track_circ(2,3,c,mpf(rho),0)
        print(f"  (2,3) about q_{k}, rho={rho}: {mp.nstr(y0,7)} -> {mp.nstr(y1,7)}")

print("\n== M on the FULL locus {a^b=ab}, including b<1 (Def 1.3's L2 excludes these) ==")
def l2(b): b=mpf(b); return (b**(1/(b-1)), b)
for (a,b,tag) in [(l2(4)[0],mpf(4),'b>1'),(l2(3)[0],mpf(3),'b>1'),(l2(mpf('1.5'))[0],mpf('1.5'),'b>1'),
                  (mpf(4),mpf('0.5'),'b<1 !'),(mpf('7.47674390611'),mpf('0.2'),'b<1 !')]:
    P=mpf(a)*b; qs=P/(P-1)
    y0,y1=track_circ(a,b,qs,mpf('0.10'),0,kind='M')
    print(f"  ({mp.nstr(a,10)},{mp.nstr(b,4)}) [{tag}] a^b-ab={mp.nstr(mpf(a)**b-P,3)} q*={mp.nstr(qs,8)}: y0={mp.nstr(y0,8)} |D|={mp.nstr(fabs(y1-y0),3)}")
