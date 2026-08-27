import sympy as sp
x=sp.symbols('x',positive=True); L=sp.symbols('L'); T2,T3=sp.symbols('T2 T3')
u=1/x
def D(e,tks):
    r=sp.diff(e,L)*u+sp.diff(e,x)
    for k,(Tk,Pk1) in tks.items(): r+=sp.diff(e,Tk)*Tk*Pk1
    return sp.expand(r)
P21=L+1; P31=sp.expand(T2*(L*P21+u)); P41=sp.expand(T3*(L*P31+u))
tks3={2:(T2,P21)}; tks4={2:(T2,P21),3:(T3,P31)}
def num(e,xv):
    return float(e.subs({L:sp.log(xv),T2:sp.Float(xv)**xv,T3:sp.Float(xv)**(sp.Float(xv)**xv),x:xv}))
for (n,P1,tks) in [(2,P21,{}),(3,P31,tks3),(4,P41,tks4)]:
    P=P1
    for m in range(1,4):
        Pe=sp.expand(P)
        lead={2:sp.Integer(1),3:T2**m,4:(T2*T3)**m}[n]*L**(m*(n-1))
        out=[]
        for xv in [1.2,1.5,2.0,3.0,5.0,10.0]:
            try: r=num(Pe,xv)/num(lead,xv); out.append((xv, num(Pe,xv)>0, round(r,5)))
            except Exception as ex: out.append((xv,'err',str(ex)[:20]))
        print("n=%d m=%d P/lead:"%(n,m), out)
        P=sp.expand(D(Pe,tks)+P1*Pe)

print("\nmax total degree in (T2,T3):")
for (n,P1,tks) in [(2,P21,{}),(3,P31,tks3),(4,P41,tks4)]:
    P=P1
    for m in range(1,5):
        Pe=sp.expand(P)
        gens=[T2,T3] if n==4 else ([T2] if n==3 else [])
        if gens:
            p=sp.Poly(Pe,*gens); md=max(sum(mo) for mo in p.monoms())
            # also per-generator max
            per=[max(mo[i] for mo in p.monoms()) for i in range(len(gens))]
        else: md,per=0,[]
        print(" n=%d m=%d maxdeg_T=%s (pred %d) per-gen %s"%(n,m,md,m*(n-2) if n>2 else 0,per))
        P=sp.expand(D(Pe,tks)+P1*Pe)
