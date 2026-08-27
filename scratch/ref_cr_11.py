"""Decisive 1-D reduction of the 'second C^2 branch'.
C^2 off (2,2) <=> L_u = lambda = -2(p-1)^2.  L_u = -2(p-1)^2 is ALGEBRAIC:
3p^2 - p*s - 4p + 2 = 0  <=>  b^2(3a^2-a) - b(a^2+4a) + 2 = 0 (quadratic in b).
Then impose h(a,b) := (b-1)ln a - ln b + 2(p-1)^2 = 0 and bracket in a."""
from mpmath import mp, mpf, log, sqrt, fabs, findroot
mp.dps = 30
def broots(a):
    A=3*a**2-a; B=-(a**2+4*a); C=mpf(2)
    if fabs(A)<mpf('1e-25'):
        return [] if fabs(B)<mpf('1e-25') else [-C/B]
    D=B**2-4*A*C
    if D<0: return []
    r=sqrt(D); return [(-B+r)/(2*A), (-B-r)/(2*A)]
def h(a,b):
    p=a*b; return (b-1)*log(a)-log(b)+2*(p-1)**2
N=8001
xs=[mpf(10)**(mpf(-8)+mpf(16)*i/(N-1)) for i in range(N)]
branches={0:[],1:[]}
for a in xs:
    rs=sorted([b for b in broots(a) if b>0])
    for i,b in enumerate(rs[:2]): branches[i].append((a,b,h(a,b)))
print("branch sample counts:", {k:len(v) for k,v in branches.items()})
sols=[]
for k,v in branches.items():
    for i in range(len(v)-1):
        a1,b1,h1=v[i]; a2,b2,h2=v[i+1]
        if h1*h2<0:
            f=lambda a: h(a, sorted([x for x in broots(a) if x>0])[k])
            try:
                r=findroot(f,(a1,a2),solver='bisect',tol=mpf('1e-40'),maxsteps=500)
                bb=sorted([x for x in broots(r) if x>0])[k]
                sols.append((k,r,bb))
            except Exception as ex: sols.append((k,a1,'FAIL '+str(ex)[:50]))
print("roots of the C^2 second branch on a in [1e-8,1e8]:")
for (k,a,b) in sols:
    if isinstance(b,str): print("   branch",k,mp.nstr(a,8),b); continue
    p=a*b
    print(f"   branch {k}: a={mp.nstr(a,16)} b={mp.nstr(b,16)} p={mp.nstr(p,10)} Lu={mp.nstr(p*(p-a-b),10)} lam={mp.nstr((b-1)*log(a)-log(b),10)} h={mp.nstr(h(a,b),3)}")
for k,v in branches.items():
    if v:
        flips=sum(1 for i in range(len(v)-1) if v[i][2]*v[i+1][2]<0)
        print(f"  branch {k}: a in [{mp.nstr(v[0][0],4)},{mp.nstr(v[-1][0],4)}], b ends {mp.nstr(v[0][1],6)}..{mp.nstr(v[-1][1],6)}, h ends {mp.nstr(v[0][2],5)}..{mp.nstr(v[-1][2],5)}, sign flips={flips}")
