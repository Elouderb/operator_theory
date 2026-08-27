"""Referee check 1: Thm 2.1 / Cor 2.2 / Rem 2.3 / Prop 2.4 / Thm 2.5 (complex_rank.md)."""
from mpmath import mp, mpf, mpc, lambertw, log, exp, pi, e, findroot, fabs, arg
mp.dps = 40
def al(q): return (1-q)/q
def zA(q,a,b): A=al(q); return A*a*b*exp(A*(a+b))
def zM(q,a,b): A=al(q); return A*mpf(a)**b*exp(A*a*b)
def qk(a,b,k): s=mpf(a)+b; p=mpf(a)*b; return s/(s+lambertw(-s/(e*p),k))
def qkM(a,b,k): P=mpf(a)*b; return P/(P+lambertw(-P/(e*mpf(a)**b),k))

print("== BP-A: z_A(q_k) + 1/e ==")
pairs=[(2,2),(2,3),(0.7,0.4),(5,1.25),(1.5,4),(10,10),(0.3,0.3),(1.2,6),(3,1.5),(1.7,4.1)]
worst=0
for (a,b) in pairs:
    for k in (0,-1,1,-2,3,-7,12):
        q=qk(a,b,k); d=fabs(zA(q,a,b)+1/e); worst=max(worst,d)
print("  max |z_A(q_k)+1/e| over 10 pairs x 7 k =", mp.nstr(worst,3))
print("== BP-M ==")
worst=0
for (a,b) in pairs:
    for k in (0,-1,1,-2,3,-7,12):
        q=qkM(a,b,k); d=fabs(zM(q,a,b)+1/e); worst=max(worst,d)
print("  max |z_M(q^M_k)+1/e| =", mp.nstr(worst,3))

print("== distinctness / !=0,1 ==")
for (a,b) in [(2,2),(2,3),(10,10)]:
    qs=[qk(a,b,k) for k in range(-6,7)]
    mind=min(fabs(qs[i]-qs[j]) for i in range(len(qs)) for j in range(i+1,len(qs)))
    print(f"  ({a},{b}) min pairwise |q_i-q_j| = {mp.nstr(mind,4)}  min|q_k|={mp.nstr(min(fabs(x) for x in qs),4)}  min|q_k-1|={mp.nstr(min(fabs(x-1) for x in qs),4)}")

print("== finiteness: p < e^(s-1)? (ln p <= s-2) ==")
for (a,b) in pairs:
    s=mpf(a)+b; p=mpf(a)*b
    print(f"  ({a},{b}) ln p={mp.nstr(log(p),6)}  s-2={mp.nstr(s-2,6)}  ok={log(p)<=s-2+mpf('1e-30')}")

print("== Rem 2.3: M exception a^b=e^(ab-1), b=1/2 ==")
for g in (0.1,3.0):
    a=findroot(lambda a: log(a)-(a-2), mpf(g)); print("  b=1/2 root a =", mp.nstr(a,12), " check a^b - e^{ab-1}:", mp.nstr(mpf(a)**mpf('0.5')-exp(a*mpf('0.5')-1),3))

print("== Prop 2.4 ==")
for (a,b) in [(2,2),(3,1.5),(2,3),(5,1.25),(0.7,0.4),(4,4),(10,10)]:
    s=mpf(a)+b;p=mpf(a)*b; z=-s/(e*p); dg=(a-1)*(b-1)
    q0=qk(a,b,0); qm=qk(a,b,-1)
    print(f"  ({a},{b}) (a-1)(b-1)={mp.nstr(dg,6)} zeta={mp.nstr(z,8)} q0={mp.nstr(q0,10)} q-1={mp.nstr(qm,10)} qstar=s/(s-1)={mp.nstr(s/(s-1),10)}")

print("== Thm 2.5 accumulation, (2,2) ==")
a,b=2,2; s=mpf(4)
for k in (1,2,5,10,50,200):
    q=qk(a,b,k); print(f"  k={k:4d} |q_k|={mp.nstr(fabs(q),7)}  s/(2pi k)={mp.nstr(s/(2*pi*k),7)} ratio={mp.nstr(fabs(q)/(s/(2*pi*k)),7)} arg={mp.nstr(arg(q),7)}")
for k in (-200,-1000,1000):
    q=qk(a,b,k); print(f"  k={k:6d} |q_k|={mp.nstr(fabs(q),7)} ratio={mp.nstr(fabs(q)/(s/(2*pi*abs(k))),8)} arg/pi={mp.nstr(arg(q)/pi,7)}")
