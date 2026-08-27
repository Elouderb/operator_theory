import sys; sys.path.insert(0,'tests')
from mpmath import mp, mpf, log, exp, sqrt, lambertw, findroot
mp.dps=60
def al(q): return (1-q)/q
def Phi(q,x): return (1-q)*x+q*log(x)
def PhiInv(q,s):
    a=al(q); return mp.re(lambertw(a*exp(s/q))/a)
def A(q,a,b): return PhiInv(q,Phi(q,a)+Phi(q,b))
def M(q,a,b): return PhiInv(q,b*Phi(q,a))
def e_q(q):
    a=al(q); return mp.re(lambertw(a)/a)
print("== Thm 5.1: W(z) = alpha * M_q(a, q ln(z/alpha)/Phi_q(a)) ==")
w=mpf(0)
for qs in ['0.1','0.3','0.5','0.7','0.9']:
    q=mpf(qs); a_=al(q)
    for astr in ['0.3','0.9','2.5','7.0']:
        a=mpf(astr)
        if abs(Phi(q,a))<1e-6: continue
        for zs in ['0.01','1','5','100','1e6']:
            z=mpf(zs); s=q*log(z/a_)/Phi(q,a)
            w=max(w,abs(a_*M(q,a,s)-mp.re(lambertw(z))))
print(" worst |alpha*M - W| over 5q x 4a x 5z =",mp.nstr(w,3))
print()
print("== Rem 5.5: rank inverse q = P/(P-Q) ==")
w1=w2=mpf(0)
for qs in ['0.15','0.35','0.55','0.75','0.95']:
    q=mpf(qs)
    for (a,b) in [(mpf('0.4'),mpf('2.2')),(mpf('3.0'),mpf('1.1')),(mpf('1.9'),mpf('5.0')),(mpf('0.7'),mpf('0.8'))]:
        y=A(q,a,b); P=a+b-y; Q=log(a*b/y); w1=max(w1,abs(P/(P-Q)-q))
        y2=M(q,a,b); P2=b*a-y2; Q2=b*log(a)-log(y2); w2=max(w2,abs(P2/(P2-Q2)-q))
print(" worst |P/(P-Q)-q| first strip =",mp.nstr(w1,3),"  second strip =",mp.nstr(w2,3))
print()
print("== REFEREE COUNTEREXAMPLE: W as ONE first-strip operation A_q on elementary data ==")
# want Phi_q(a)+Phi_q(b) = t := q ln(z/alpha).  Set c := a+b (elementary), then ab = (z/alpha) e^{-alpha c}.
# a,b = (c +- sqrt(c^2 - 4(z/alpha)e^{-alpha c}))/2 ; choose c = 2 sqrt(z/alpha) + 1 (guarantees disc>0).
def AB(q,z):
    A_=al(q); c=2*sqrt(z/A_)+1; p=(z/A_)*exp(-A_*c); d=sqrt(c*c-4*p)
    a=(c+d)/2; return a, p/a   # b=p/a avoids cancellation
w3=mpf(0)
for qs in ['0.1','0.25','0.5','0.75','0.9']:
    q=mpf(qs); A_=al(q)
    for zs in ['0.001','0.1','1','3','20','500','1e5']:
        z=mpf(zs); a,b=AB(q,z)
        assert a>0 and b>0, (q,z,a,b)
        val=A_*A(q,a,b); ref=mp.re(lambertw(z)); w3=max(w3,abs(val-ref))
        if qs=='0.5' and zs in ('1','20'):
            print("  q=0.5 z=%-5s a=%.10f b=%.10f  alpha*A_q(a,b)=%.15f  W(z)=%.15f"%(zs,a,b,val,ref))
print(" worst |alpha*A_q(a,b) - W(z)| over 5q x 7z =",mp.nstr(w3,3))
