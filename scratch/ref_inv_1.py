import sys; sys.path.insert(0,'tests')
from mpmath import mp, mpf, lambertw, log, exp, mpmathify
mp.dps=40
def al(q): return (1-q)/q
def Phi(q,x): return (1-q)*x+q*log(x)
def PhiInv(q,s):
    a=al(q); return mp.re(lambertw(a*exp(s/q))/a)
def A(q,a,b): return PhiInv(q,Phi(q,a)+Phi(q,b))
def M(q,a,b): return PhiInv(q,b*Phi(q,a))
def S(q,a,b): return PhiInv(q,Phi(q,a)-Phi(q,b))
def eq_(q):
    a=al(q); return mp.re(lambertw(a)/a)
def iota(q,b): return PhiInv(q,-Phi(q,b))
Q=[mpf(x) for x in ['0.05','0.1','0.2','0.3','0.4','0.5','0.6','0.7','0.8','0.9','0.95','0.99']]
PTS=[(mpf('0.3'),mpf('2.7')),(mpf('2.7'),mpf('0.3')),(mpf('1.0'),mpf('5.0')),(mpf('4.0'),mpf('4.0')),
     (mpf('0.01'),mpf('0.02')),(mpf('7.5'),mpf('1.25')),(mpf('0.5'),mpf('0.5')),(mpf('3.0'),mpf('1.0')),
     (mpf('1.7'),mpf('1.6')),(mpf('10'),mpf('0.1')),(mpf('0.9'),mpf('1.1')),(mpf('6.0'),mpf('2.0'))]
tol=mpf(10)**-25
bad=0
def chk(c,m):
    global bad
    if not c: bad+=1; print("FAIL",m)
# Thm 2.1 cancellation, 12 q x 12 points
for q in Q:
    for (a,b) in PTS:
        chk(abs(S(q,A(q,a,b),b)-a)<tol*max(1,a),"2.1(1)a q=%s"%q)
        chk(abs(A(q,S(q,a,b),b)-a)<tol*max(1,a),"2.1(1)b q=%s"%q)
        if b!=0: chk(abs(M(q,M(q,a,b),1/b)-a)<tol*max(1,a),"2.1(2) q=%s"%q)
        if abs(Phi(q,a))>mpf(10)**-8:
            chk(abs(Phi(q,M(q,a,b))/Phi(q,a)-b)<tol*max(1,b),"2.1(3) q=%s"%q)
        s,t=b,mpf('-1.3')
        chk(abs(M(q,M(q,a,s),t)-M(q,a,s*t))<tol*max(1,a),"2.1(4) q=%s"%q)
        chk(abs(M(q,a,1)-a)<tol*max(1,a),"2.1(4)unit")
        # Thm 1.2 / 1.1
        chk(abs(iota(q,b)-M(q,b,-1))<tol,"1.2 q=%s"%q)
        chk(abs(A(q,b,iota(q,b))-eq_(q))<tol,"1.1 inverse")
        chk(abs(iota(q,b)-mp.re(lambertw(al(q)*b**-1*exp(-al(q)*b))/al(q)))<tol,"1.1 closed form")
        chk(abs(S(q,a,b)-mp.re(lambertw(al(q)*(a/b)*exp(al(q)*(a-b)))/al(q)))<tol,"1.3 closed form")
        # Prop 2.3
        y=a
        chk(abs(M(q,M(q,y,1/b),b)-y)<tol*max(1,y),"2.3(1)")
        if abs(Phi(q,b))>mpf(10)**-8:
            chk(abs(M(q,b,Phi(q,y)/Phi(q,b))-y)<tol*max(1,y),"2.3(2)")
        # Cor 2.2 m_0
        chk(abs(M(q,a,0)-eq_(q))<tol,"2.2 m0")
        # Thm 3.2(1),(3)
        chk(abs(S(q,a,a)-eq_(q))<tol,"3.2(1)")
print("bad=",bad)
# Thm 1.4(2) limits
print("--- Thm 1.4(2): a=3,b=1 (a>b, lim 2); a=1,b=3 (a<b, lim 0); a=b=2 -> e_q")
for q in ['0.5','0.1','0.01','0.001','1e-4','1e-6']:
    q=mpf(q)
    print("q=%-8s S(3,1)=%.12f  S(1,3)=%.3e  S(2,2)=e_q=%.6e"%(q,S(q,3,1),S(q,1,3),eq_(q)))
