import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from mpmath import mp, mpf, lambertw, log, exp, findroot, diff
import test_super_root_path as S
mp.dps=25
T,Lq,eq_,ap_,Ph,Phinv,Mq,fq,al = S.T,S.Lq,S.eq_,S.ap_,S.Ph,S.Phinv,S.Mq,S.fq,S.al
def Ndef(q,n,g):
    u=g
    for _ in range(n): u=g*Phinv(q,u)
    return u
print("=== I. Thm 4.5 deformed nesting: Phi_q(T_q(a,n)) = N^(q)_{n-1}(Phi_q(a)), n=1..6 ===")
for qs in ['0.4','0.7','1']:
    q=mpf(qs); a=(eq_(q)+ap_(q))/2; g=Ph(q,a); errs=[]
    y=mpf(1)
    for n in range(1,7):
        y=fq(q,a,y); errs.append(abs(Ph(q,y)-Ndef(q,n-1,g)))
    print(f"  q={qs} a={mp.nstr(a,8)}: max err n=1..6 = {mp.nstr(max(errs),4)}")
    # base check h=0
    print(f"      u_0=Phi_q(1)={mp.nstr(Ph(q,mpf(1)),4)}  (=1-q)   Phi^-1(1-q)={mp.nstr(Phinv(q,1-q),12)} (=1)")
print("=== J. Cor 4.6(2) / Thm 4.3: W^(q)_inf(U)=U/Phi^-1(U); sroot_inf=M_q(y,1/y)=W(a y^(1/y) e^a)/a ===")
for qs in ['0.4','0.7','1']:
    q=mpf(qs)
    for ystr in ['1.2','1.8']:
        y=mpf(ystr); m=Mq(q,y,1/y)
        if q==1: wf=y**(1/y)
        else:
            A=al(q); wf=mp.re(lambertw(A*y**(1/y)*exp(A))/A)
        Lm=Lq(q,m)
        print(f"  q={qs} y={ystr}: M_q(y,1/y)={mp.nstr(m,14)} Wform={mp.nstr(wf,14)} L(M)={mp.nstr(Lm,14)} |L(M)-y|={mp.nstr(abs(Lm-y),3)}")
print("=== K. Thm 4.2 / self_root: a*_q (fold of S_q) vs e_q ===")
for qs in ['0.1','0.3','0.5','0.8','0.99','1']:
    q=mpf(qs)
    Sp=lambda a: 2*(1-q)*a+q*log(a)+q
    astar=findroot(Sp, mpf('0.2') if q<mpf('0.9') else mpf('0.36'))
    print(f"  q={qs:5}: a*_q={mp.nstr(astar,10)}  e_q={mp.nstr(eq_(q),10)}  a*<e_q: {astar<eq_(q)}")
