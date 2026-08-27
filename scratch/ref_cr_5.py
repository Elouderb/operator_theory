"""Referee check 5: Lem 4.3, Thm 4.4/4.5, Cor 4.6 - monodromy on/off locus for A and M."""
from mpmath import mp, mpf, mpc, lambertw, log, exp, pi, e, findroot, fabs, diff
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
def track(a,b,center,rho,k0,N=1600,turns=1,kind='A'):
    R=rhsA if kind=='A' else rhsM; Z=zA if kind=='A' else zM
    q=center+rho; y=lambertw(Z(q,a,b),k0)/al(q); y0=y
    for n in range(1,N*turns+1):
        q=center+rho*exp(mpc(0,1)*2*pi*mpf(n)/N)
        y=findroot(lambda t: al(q)*t+log(t)-R(q,a,b), y)
    return y0, y

print("== Lem 4.3: |dz/dq| at the branch points ==")
for (a,b,tag) in [(2,2,'L1'),(3,1.5,'L1'),(5,1.25,'L1'),(1.2,6,'L1'),(2,3,'off'),(2,5,'off'),(1.5,4,'off'),(10,10,'off')]:
    ds=[]
    for k in (0,-1):
        q=bp(a,b,k,'A'); ds.append(fabs(diff(lambda t: zA(t,a,b), q)))
    print(f"  A ({a},{b}) [{tag}] |dz_A/dq| at q_0,q_-1 = {mp.nstr(ds[0],4)}, {mp.nstr(ds[1],4)}")

print("\n== Thm 4.4: A-monodromy about q* (on L1) / about each simple q_k (off L1) ==")
L1=[(2,2),(3,mpf(3)/2),(5,mpf(5)/4),(mpf(6)/5,6)]
for (a,b) in L1:
    C=mpf(a)+b; qs=C/(C-1)
    for k0 in (0,-1):
        y0,y1=track(a,b,qs,mpf('0.10'),k0)
        print(f"  ON  ({mp.nstr(a,4)},{mp.nstr(b,4)}) start k={k0}: y0={mp.nstr(y0,10)} -> {mp.nstr(y1,10)}  |D|={mp.nstr(fabs(y1-y0),3)}")
OFF=[(2,3),(2,5),(1.5,4),(1.7,4.1)]
for (a,b) in OFF:
    for k in (0,-1):
        c=bp(a,b,k,'A')
        y0,y1=track(a,b,c,mpf('0.05'),0)
        print(f"  OFF ({a},{b}) about q_{k}={mp.nstr(c,8)}: {mp.nstr(y0,8)} -> {mp.nstr(y1,8)} |D|={mp.nstr(fabs(y1-y0),3)}")
    # loop about both
    c0,c1=bp(a,b,0,'A'),bp(a,b,-1,'A'); cen=(c0+c1)/2; rr=fabs(c1-c0)/2+mpf('0.06')
    y0,y1=track(a,b,cen,rr,0,N=2400)
    print(f"  OFF ({a},{b}) about BOTH (centre {mp.nstr(cen,6)}, r={mp.nstr(rr,4)}): |D|={mp.nstr(fabs(y1-y0),3)}")

print("\n== Cor 4.6: M-monodromy, on L2 (incl. a b<1 point!) / off L2 ==")
def l2(b): b=mpf(b); return (b**(1/(b-1)), b)
ONM=[l2(4), l2(3), l2(mpf('1.5')), (mpf(4),mpf('0.5'))]
for (a,b) in ONM:
    P=mpf(a)*b; qs=P/(P-1)
    y0,y1=track(a,b,qs,mpf('0.10'),0,kind='M')
    print(f"  ON-L2 (a={mp.nstr(a,10)},b={mp.nstr(b,4)}) a^b={mp.nstr(mpf(a)**b,8)} ab={mp.nstr(P,8)} q*={mp.nstr(qs,8)}: |D|={mp.nstr(fabs(y1-y0),3)}")
for (a,b) in [(2,3),(2,5),(1.7,4.1)]:
    for k in (0,-1):
        c=bp(a,b,k,'M')
        y0,y1=track(a,b,c,mpf('0.05'),0,kind='M')
        print(f"  OFF-L2 ({a},{b}) about q^M_{k}={mp.nstr(c,8)}: {mp.nstr(y0,8)} -> {mp.nstr(y1,8)} |D|={mp.nstr(fabs(y1-y0),3)}")
