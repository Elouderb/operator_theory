import sys; sys.path.insert(0,'tests')
from mpmath import mp, mpf, log, exp
mp.dps=30
from test_third_strip import al, Phi, PhiInv, f, finv, e_q, a_plus, Lfix, mult, K_of
def M(q,a,b): return PhiInv(q,b*Phi(q,a))
print("== Thm 2.5: T_q(b,-1) vs (1-q)/Phi_q(b), Koenigs harness ==")
worst=mpf(0)
for qs in ['0.2','0.4','0.5','0.6','0.8']:
    q=mpf(qs); eq=e_q(q); ap=a_plus(q)
    bs=[eq+(1-eq)*mpf(t) for t in ['0.2','0.5','0.8']]+[1+(ap-1)*mpf(t) for t in ['0.2','0.5','0.8']]
    for b in bs:
        K=K_of(q,b); T=K.T(mpf(-1)); cf=(1-q)/Phi(q,b)
        d=abs(T-cf); worst=max(worst,d)
        print(" q=%-4s b=%-12.8f T(-1)=%-14.10f (1-q)/Phi=%-14.10f  |d|=%.2e"%(q,b,T,cf,d))
print("worst |T(-1)-(1-q)/Phi| =",mp.nstr(worst,3))
print()
print("== Thm 2.6: P_q(a,b)=M_q(a,T(b,-1)) vs M_q(1, Phi a/Phi b) ==")
w2=mpf(0)
for qs in ['0.3','0.5','0.7']:
    q=mpf(qs); eq=e_q(q); ap=a_plus(q)
    for b in [eq+(1-eq)*mpf('0.4'), 1+(ap-1)*mpf('0.6')]:
        K=K_of(q,b); Tm1=K.T(mpf(-1))
        for a in ['0.2','0.8','1.5','3.0']:
            a=mpf(a); P=M(q,a,Tm1); R=M(q,1,Phi(q,a)/Phi(q,b))
            w2=max(w2,abs(P-R))
print("worst |P - M(1,a/_R b)| =",mp.nstr(w2,3))
