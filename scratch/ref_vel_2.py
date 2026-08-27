from mpmath import mp, mpf, log, exp, lambertw, findroot, e
mp.dps = 30
def Phi(q,x): return (1-q)*x + q*log(x)
def Phip(q,x): return (1-q) + q/x
def inv(q,s):
    al=(1-q)/q; return lambertw(al*exp(s/q))/al
def A(q,a,b): return inv(q, Phi(q,a)+Phi(q,b))
def M(q,a,b): return inv(q, b*Phi(q,a))
def sgn(x): return 0 if x==0 else (1 if x>0 else -1)
# --- Thm 4.1 / 2.1 sign scan on a grid incl. small values ---
bad1=bad2=0; n=0
qs=[mpf(k)/10 for k in range(1,10)]
grid=[mpf(i)/8 for i in range(1,81)]   # 0.125 .. 10.0
for a in grid:
    for b in grid:
        for q in qs:
            n+=1
            y=A(q,a,b); v1=(y-(a+b))/(q*Phip(q,y))
            if sgn(v1)!=sgn(a*b-a-b) and abs(v1)>mpf('1e-25'): bad1+=1
            y2=M(q,a,b); v2=(y2-a*b)/(q*Phip(q,y2))
            if sgn(v2)!=sgn(a**b-a*b) and abs(v2)>mpf('1e-25'): bad2+=1
print("sign scan samples:",n,"strip1 mismatches:",bad1,"strip2 mismatches:",bad2)
# --- L2 branch enumeration: does {b^(1/(b-1)) : b>1} u {a=1} u {b=1} cover L2? ---
tests=[(4,mpf('0.5')),(mpf('0.25'),mpf('0.5'))]
print("--- L2 completeness check ---")
for b in [mpf('0.2'),mpf('0.5'),mpf('0.8'),mpf('0.95')]:
    a=b**(1/(b-1))
    print("b=",mp.nstr(b,4),"a=b^(1/(b-1))=",mp.nstr(a,12),
          " a^b-ab=",mp.nstr(a**b-a*b,6), " a>1?",a>1, " covered by doc's list?", False)
# --- Lemma 2.5: fine scan for L1 n L2 ---
print("--- Lemma 2.5 scan on L1 (a>1, b=a/(a-1)) ---")
def h(a): 
    b=a/(a-1); return a**b - a*b
prev=None; roots=[]
aa=mpf('1.0001')
while aa<mpf('2000'):
    v=h(aa)
    if prev is not None and sgn(v)!=sgn(prev[1]):
        r=findroot(h,(prev[0],aa),solver='bisect',tol=mpf('1e-40'))
        roots.append(r)
    prev=(aa,v)
    aa=aa*mpf('1.0005') if aa>2 else aa+mpf('0.0002')
print("sign-change roots of a^b-ab on L1:",[mp.nstr(r,20) for r in roots])
print("h(1.0001)=",mp.nstr(h(mpf('1.0001')),6),"h(1.5)=",mp.nstr(h(mpf('1.5')),6),
      "h(3)=",mp.nstr(h(mpf(3)),6),"h(100)=",mp.nstr(h(mpf(100)),6),"h(1e6)=",mp.nstr(h(mpf('1e6')),6))
