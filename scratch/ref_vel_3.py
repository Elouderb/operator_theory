import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from test_third_strip import (mp, mpf, log, exp, Phi, PhiInv, f, e_q, C, a_plus,
                              Lfix, lam, mult, K_of, E)
mp.dps = 30
def Phip(q,x): return (1-q)+q/x
def dqM(q,a,b):
    y=PhiInv(q,b*Phi(q,a)); return (y-a*b)/(q*Phip(q,y))
# Obs 5.0
print("--- Obs 5.0: a+(q) < e^(1/e)=%s ---"%mp.nstr(exp(1/E),10))
for q in ['0.01','0.1','0.5','0.9','0.999','0.99999']:
    q=mpf(q); ap=a_plus(q)
    print(" q=%-8s a+=%s  C_q(a+)=%s  a+<e^(1/e)? %s  a+>1? %s"%(
        mp.nstr(q,6),mp.nstr(ap,12),mp.nstr(C(q,ap),8),ap<exp(1/E),ap>1))
# V3' vs Koenigs central differences
print("--- Prop 5.4 (V3') vs central differences of Koenigs T ---")
def Dn(q,a,N):
    y=mpf(1); D=mpf(0); out={0:mpf(0)}
    # y_0=1, D_0=0 ; y_1=a, D_1=0
    y=a; D=mpf(0); out[1]=mpf(0)
    for n in range(1,N):
        yn1=PhiInv(q,y*Phi(q,a))
        D=(yn1-a*y)/(q*Phip(q,yn1)) + Phi(q,a)/Phip(q,yn1)*D
        y=yn1; out[n+1]=D
    return out
for (q,a) in [('0.5','0.8'),('0.5','1.15'),('0.4','0.5')]:
    q=mpf(q); a=mpf(a); d=Dn(q,a,5)
    h=mpf('1e-8'); row=[]
    for n in [2,3,4]:
        cd=(K_of(q+h,a).T(n)-K_of(q-h,a).T(n))/(2*h)
        row.append((n,d[n],cd,abs(d[n]-cd)))
    print(" (q,a)=(%s,%s)"%(mp.nstr(q,4),mp.nstr(a,4)))
    for n,v,cd,err in row:
        print("    D_%d = %s   centraldiff=%s   |diff|=%s"%(n,mp.nstr(v,11),mp.nstr(cd,11),mp.nstr(err,3)))
# D_n -> dqL
print("--- Rem 5.5: D_n -> dqL = -(a-1)L^2/(q^2(1-lnL)) ---")
for (q,a) in [('0.5','0.8'),('0.5','1.15'),('0.4','0.5'),('0.6','1.17647')]:
    q=mpf(q); a=mpf(a); L=Lfix(q,a)
    dqL=-(a-1)*L**2/(q**2*(1-log(L)))
    d=Dn(q,a,600)[600]
    print("  (q,a)=(%s,%s) L=%s dqL=%s D_600=%s |diff|=%s sign(1-a)ok=%s"%(
      mp.nstr(q,4),mp.nstr(a,6),mp.nstr(L,8),mp.nstr(dqL,10),mp.nstr(d,10),
      mp.nstr(abs(d-dqL),3), (dqL>0)==(a<1)))
