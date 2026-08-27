import mpmath as mp
mp.mp.dps=30
def Phi(q,x): return (1-q)*x+q*mp.log(x)
def dPhi(q,x): return (1-q)+q/x
def PhiInv(q,t): return mp.exp(t) if q==1 else mp.findroot(lambda x: Phi(q,x)-t, mp.exp(t/q) if t<-1 else 1+t)
def M(q,a,b): return PhiInv(q,b*Phi(q,a))
def Tn(q,a,n):
    y=mp.mpf(1)
    for _ in range(n): y=M(q,a,y)
    return y
for qs,as_ in [('0.5','1.10'),('0.75','1.20'),('1','1.30')]:
    q,a=mp.mpf(qs),mp.mpf(as_)
    A=mp.mpf(0); y=mp.mpf(1); ok=True; pos=True
    for n in range(0,7):
        y1=M(q,a,y)
        A1=y*dPhi(q,a)/dPhi(q,y1)+Phi(q,a)/dPhi(q,y1)*A
        num=mp.diff(lambda b: Tn(q,b,n+1), a)
        if abs(A1-num)>mp.mpf(10)**-20: ok=False; print("  mismatch n",n+1,mp.nstr(A1-num,3))
        if A1<=0: pos=False
        A,y=A1,y1
    print(qs,as_,"(A4) matches mpmath.diff n<=7:",ok," all A_n>0:",pos," A_1 check:",mp.nstr(dPhi(q,a)/dPhi(q,a),3))
