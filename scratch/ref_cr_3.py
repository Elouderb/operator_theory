"""Referee check 3: Rem 2.7 index detail; Thm 3.3-3.5 / Rem 3.6 (D(a,b), 2[r]2=4)."""
from mpmath import mp, mpf, mpc, lambertw, log, exp, pi, e, findroot, fabs, im, re, cot, sqrt
mp.dps = 40
def al(q): return (1-q)/q
def zA(q,a,b): A=al(q); return A*a*b*exp(A*(a+b))
def germ_newton(q,a,b,y0):
    A=al(q); rhs=A*(mpf(a)+b)+log(mpc(mpf(a)*b))
    return findroot(lambda y: A*y+log(y)-rhs, y0)

print("== Rem 2.7 index table, (2,3), |q|=0.15, with residuals ==")
a,b=2,3; rho=mpf('0.15')
y=germ_newton(mpc(rho,0),a,b,mpc(5))
for n in range(12):
    q=rho*exp(mpc(0,1)*2*pi*mpf(n)/12); y=germ_newton(q,a,b,y)
    A=al(q); z=zA(q,a,b)
    cand=sorted(range(-40,41), key=lambda k: fabs(lambertw(z,k)/A-y))[:2]
    r1=fabs(lambertw(z,cand[0])/A-y); r2=fabs(lambertw(z,cand[1])/A-y)
    print(f"  n={n:2d} best k={cand[0]:3d} res={mp.nstr(r1,3)}   2nd k={cand[1]:3d} res={mp.nstr(r2,3)}")

print("\n== Thm 3.3/3.4: D(a,b) for C=4 ==")
C=mpf(4)
def in_R0(u):
    y=im(u)
    if fabs(y)>=pi: return False
    if fabs(y)<mpf('1e-30'): return re(u)>-1
    return re(u) > -y/mp.tan(y)
def qofu(u): return C/(C+u)
# real trace
for r in ['0.001','0.5','1.0','1.3','1.333333','1.3333334','1.4','2.0','-0.5','-3']:
    q=mpf(r); u=C*al(q); print(f"  q={r:>10}  u={mp.nstr(u,8)}  in R0 = {in_R0(mpc(u,0))}")
print("  q* = C/(C-1) =", mp.nstr(C/(C-1),12))
# boundary parametrisation, extent, inscribed disc
mx_im=mpf(0); arg_mx=None; mx_re=mpf(0); mind=mpf(10)
cen=C/(2*(C-1))
N=200000
for j in range(1,N):
    eta=-pi+2*pi*mpf(j)/N
    u=-eta/mp.tan(eta)+mpc(0,1)*eta
    q=qofu(u)
    if fabs(im(q))>mx_im: mx_im=fabs(im(q)); arg_mx=re(q)
    mx_re=max(mx_re,re(q))
    mind=min(mind, cen-fabs(q-cen))
print(f"  max |Im q| = {mp.nstr(mx_im,8)} at Re q = {mp.nstr(arg_mx,7)}   max Re q = {mp.nstr(mx_re,8)}")
print(f"  inscribed disc centre={mp.nstr(cen,8)} radius={mp.nstr(cen,8)};  min(radius - |q-centre|) = {mp.nstr(mind,4)} (>=0 required)")
print("\n== Thm 3.5(2) arithmetic ==")
q=mpf(3)/2
Phi=lambda q,x:(1-q)*x+q*log(x)
print("  Phi_{3/2}(4) =", mp.nstr(Phi(q,mpf(4)),16), "  2*Phi_{3/2}(2) =", mp.nstr(2*Phi(q,mpf(2)),16),
      "  diff:", mp.nstr(Phi(q,mpf(4))-2*Phi(q,mpf(2)),3))
print("  -1/alpha(3/2) =", mp.nstr(-1/al(q),12), " (critical pt x*=q/(q-1))")
print("  A_{1.5}(2,2) principal =", mp.nstr(lambertw(zA(q,2,2),0)/al(q),12))
print("  W_{-1} root         =", mp.nstr(lambertw(zA(q,2,2),-1)/al(q),12))
print("\n== Rem 3.6: |A_q(2,2)-4| for random q in D(2,2) ==")
import random
random.seed(7); worst=mpf(0); n=0
while n<300:
    x=mpf(random.uniform(-0.2,1.5)); yv=mpf(random.uniform(-0.5,0.5)); q=mpc(x,yv)
    if fabs(q)<mpf('1e-3'): continue
    u=C*al(q)
    if not in_R0(u): continue
    n+=1
    worst=max(worst, fabs(lambertw(zA(q,2,2),0)/al(q)-4))
print(f"  {n} points in D(2,2): max |W_0(z_A)/alpha - 4| = {mp.nstr(worst,3)}")
for q in [mpc('1.5',0),mpc('2',0),mpc('1.4','0.3'),mpc('-0.3','0.2'),mpc('0.9','0.5'),mpc('1.34',0)]:
    print(f"  outside test q={q}: inR0={in_R0(C*al(q))} err={mp.nstr(fabs(lambertw(zA(q,2,2),0)/al(q)-4),6)}")
