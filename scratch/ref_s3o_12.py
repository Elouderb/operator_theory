import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from ref_s3o_lib import *
mp.dps=60
q,a=mpf('0.99'),mpf('0.999')
L=Lfix(q,a); P=Phi(q,a); lam=mult(q,a)
print("=== L. (0.99,0.999): locate y with eta'(y)<0, cross-check with the Koenigs harness ===")
print(f"  L={mp.nstr(L,10)} lam={mp.nstr(lam,8)} kappa={mp.nstr(P/(1-q),8)} m_claimed={mp.nstr(log(P/(1-q))/log(lam),8)}")
best=None
for i in range(24):
    x0=mpf(10)**(-30)*exp(mpf(i)/24*(-log(lam)))
    y=L+x0; et=x0; ep=mpf(1); rec=[]
    while y<mpf(10)**60:
        dP=(1-q)+q/y; z=Phi(q,y)/P; et=et*dP/P; ep=ep-P*q/(y**2*dP**2)*et; y=z
        rec.append((y,ep))
    neg=[(yy,ee) for yy,ee in rec if ee<0]
    if neg and (best is None or neg[0][1]<best[1]): best=(neg[0][0],neg[0][1],i,[r for r in rec if r[0]<mpf(10)**12][-6:])
print(f"  first y with eta'<0: y={mp.nstr(best[0],8)}  eta'={mp.nstr(best[1],8)}  (phase index {best[2]})")
print("  backward-recursion eta' at moderate y on that orbit (for harness cross-check):")
for yy,ee in best[3]: print(f"     y={mp.nstr(yy,10):16s} eta'={mp.nstr(ee,10)}")
# harness cross-check at those y
K=K_of(q,a)
def dpsi(K,y):
    z,n,prod=y,0,mpf(1)
    while abs(z-K.L)>K.tol and n<20000:
        prod*=fp(q,a,z); z=f(q,a,z); n+=1
    dser=sum(k*K.c[k]*(z-K.L)**(k-1) for k in range(1,K.N+1))
    return dser*prod/K.lm**n
def eta_h(y): return K.psi(y)/dpsi(K,y)
print("  harness (Schroeder series + forward orbit) eta' at the same y:")
for yy,ee in best[3]:
    try:
        v=diff(lambda t: eta_h(t), yy)
        print(f"     y={mp.nstr(yy,10):16s} eta'_harness={mp.nstr(v,10)}   backward={mp.nstr(ee,10)}  reldiff={mp.nstr(abs(v-ee)/abs(ee),3)}")
    except Exception as ex: print(f"     y={mp.nstr(yy,6)} harness failed: {ex}")
