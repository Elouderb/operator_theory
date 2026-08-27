import sympy as sp
x=sp.symbols('x',positive=True); L=sp.symbols('L'); T2,T3=sp.symbols('T2 T3')
u=1/x
def D(e,tks):
    r=sp.diff(e,L)*u+sp.diff(e,x)
    for k,(Tk,Pk1) in tks.items(): r+=sp.diff(e,Tk)*Tk*Pk1
    return sp.expand(r)
P21=L+1
tks3={2:(T2,P21)}
P31=sp.expand(T2*(L*P21+u))
tks4={2:(T2,P21),3:(T3,P31)}
subs_={T2:x**x,T3:x**(x**x),L:sp.log(x)}
t={0:sp.Integer(1)}
for n in range(1,5): t[n]=x**t[n-1]
for (n,P1,tks,mmax) in [(2,P21,{},3),(3,P31,tks3,3),(4,sp.expand(T3*(L*P31+u)),tks4,2)]:
    P=P1
    for m in range(1,mmax+1):
        Pe=sp.expand(P)
        dg=sp.Poly(Pe,L).degree(); lc=sp.simplify(sp.Poly(Pe,L).LC())
        pred_lc={2:sp.Integer(1),3:T2**m,4:(T2*T3)**m}[n]
        ok_deriv=sp.simplify(sp.diff(t[n],x,m)/t[n]-Pe.subs(subs_))==0
        print(f"n={n} m={m} deg_l={dg} (pred {m*(n-1)}) lc_ok={sp.simplify(lc-pred_lc)==0} deriv_ok={ok_deriv}")
        P=sp.expand(D(Pe,tks)+P1*Pe)
