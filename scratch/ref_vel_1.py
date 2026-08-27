from mpmath import mp, mpf, log, exp, lambertw, diff, findroot
mp.dps = 40
def Phi(q,x): return (1-q)*x + q*log(x)
def Phip(q,x): return (1-q) + q/x
def Ainv(q,s):
    al=(1-q)/q
    return lambertw(al*exp(s/q))/al
def A(q,a,b): return Ainv(q, Phi(q,a)+Phi(q,b))
def M(q,a,b): return Ainv(q, b*Phi(q,a))
def V1(q,a,b):
    y=A(q,a,b); return (y-(a+b))/(q*Phip(q,y)), log(a*b/y)/((1-q)*Phip(q,y))
def V2(q,a,b):
    y=M(q,a,b); return (y-a*b)/(q*Phip(q,y)), log(a**b/y)/((1-q)*Phip(q,y))
pts=[(0.3,0.4),(0.5,0.5),(0.7,2.0),(1.2,7.0),(1.5,3.0),(2.0,2.0),(2.0,3.0),(2.5,2.5),
     (3.0,0.5),(3.0,4.0),(4.0,1.2),(6.0,1.1),(0.3,5.0),(10.0,0.4),(1.1,11.0),(0.9,0.9),
     (5.0,0.2),(1.05,21.0),(8.0,8.0),(0.05,0.07),(1.0,1.0),(1.0,5.0),(7.0,1.0)]
qs=[mpf('0.05'),mpf('0.25'),mpf('0.5'),mpf('0.75'),mpf('0.95')]
w1=w2=w3=w4=mpf(0)
for (a,b) in pts:
    a=mpf(a); b=mpf(b)
    for q in qs:
        d1=diff(lambda t: A(t,a,b), q); f1,g1=V1(q,a,b)
        d2=diff(lambda t: M(t,a,b), q); f2,g2=V2(q,a,b)
        w1=max(w1,abs(d1-f1)); w2=max(w2,abs(f1-g1))
        w3=max(w3,abs(d2-f2)); w4=max(w4,abs(f2-g2))
print("max |numdiff-V1_S| =",mp.nstr(w1,6))
print("max |V1_S-V1_P|    =",mp.nstr(w2,6))
print("max |numdiff-V2_S| =",mp.nstr(w3,6))
print("max |V2_S-V2_P|    =",mp.nstr(w4,6))
# endpoint limits
print("--- endpoints (q->0,1) ---")
for (a,b) in [(2.0,3.0),(0.5,4.0),(3.0,0.5)]:
    a=mpf(a);b=mpf(b)
    e=mpf('1e-12')
    print((float(a),float(b)),
      "A q->0:",mp.nstr(V1(e,a,b)[1],10),"vs",mp.nstr(log(a*b/(a+b)),10),
      "| A q->1:",mp.nstr(V1(1-e,a,b)[0],10),"vs",mp.nstr(a*b*(a*b-a-b),10))
    print("      M q->0:",mp.nstr(V2(e,a,b)[1],10),"vs",mp.nstr((b-1)*log(a)-log(b),10),
      "| M q->1:",mp.nstr(V2(1-e,a,b)[0],10),"vs",mp.nstr(a**b*(a**b-a*b),10))
