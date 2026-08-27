"""q=1 loop index shift (Thm 2.8(3)(ii), Rem 4.8) + the Gamma gap a in (0.4725,1.02)."""
from mpmath import mp, mpf, mpc, lambertw, log, exp, pi, e, findroot, fabs
mp.dps = 30
def al(q): return (1-q)/q
def zA(q,a,b): A=al(q); return A*mpf(a)*b*exp(A*(mpf(a)+b))
def rhsA(q,a,b): A=al(q); return A*(mpf(a)+b)+log(mpc(mpf(a)*b))
a,b=2,3
print("== loop |q-1|=0.20, (2,3), starting on sheet k0 ==")
for k0 in (-1,1,2,-3,0):
    rho=mpf('0.20'); q=1+rho
    y=lambertw(zA(q,a,b),k0)/al(q); y0=y; N=6000
    try:
        for n in range(1,N+1):
            q=1+rho*exp(mpc(0,1)*2*pi*mpf(n)/N)
            y=findroot(lambda t: al(q)*t+log(t)-rhsA(q,a,b), y)
    except Exception as ex:
        print(f"  k0={k0}: FAILED {str(ex)[:60]}"); continue
    q=1+rho; A=al(q); z=zA(q,a,b)
    cand=sorted(range(-20,21), key=lambda k: fabs(lambertw(z,k)/A-y))
    print(f"  k0={k0:3d}: y0={mp.nstr(y0,8)} -> k_end={cand[0]:3d} (res {mp.nstr(fabs(lambertw(z,cand[0])/A-y),3)})  shift={cand[0]-k0:+d}")
print("\n== Gamma: is there really no solution for a in (0.4725,1.02)? ==")
def Lu(a,b): p=a*b; return p*(p-a-b)
def Rv(a,b): return (b-1)*log(a)-log(b)
def G(a,b): return Lu(a,b)-Rv(a,b)
for aa in ['0.40','0.45','0.47','0.472','0.4725','0.473','0.48','0.55','0.7','0.9','1.0','1.02','1.025','1.03']:
    A=mpf(aa)
    vals=[]; prev=None; flips=0
    bs=[mpf(10)**(mpf(-3)+mpf(6)*i/2999) for i in range(3000)]
    for B in bs:
        v=G(A,B)
        if prev is not None and prev*v<0: flips+=1
        prev=v
    print(f"  a={aa:>7}: sign changes of Lu-Rv over b in [1e-3,1e3]: {flips}")
