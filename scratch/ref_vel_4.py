from mpmath import mp, mpf, log, exp, lambertw, findroot
mp.dps=30
def Phi(q,x): return (1-q)*x+q*log(x)
def inv(q,s):
    al=(1-q)/q; return lambertw(al*exp(s/q))/al
def A(q,a,b): return inv(q,Phi(q,a)+Phi(q,b))
def M(q,a,b): return inv(q,b*Phi(q,a))
print("--- Thm 6.4: rational q = P/(P-Q); y INSIDE the sandwich ---")
bad=0;n=0
for (a,b) in [(2,3),(0.5,4),(3,0.5),(1.2,7),(0.3,5),(6,1.1)]:
    a=mpf(a);b=mpf(b)
    for t in ['0.1','0.37','0.62','0.9']:
        for strip in (1,2):
            q0=mpf(t); y=A(q0,a,b) if strip==1 else M(q0,a,b)
            if strip==1: P=a+b-y; Q=log(a*b/y)
            else:        P=a*b-y; Q=b*log(a)-log(y)
            q=P/(P-Q); n+=1
            back = A(q,a,b) if strip==1 else M(q,a,b)
            if abs(q-q0)>mpf('1e-25') or abs(back-y)>mpf('1e-25'): bad+=1
            if P*Q>=0: print("   !! PQ>=0 inside sandwich",a,b,t,strip)
print("  round-trips:",n," failures:",bad)
print("--- y OUTSIDE the sandwich: is the rational q admissible? ---")
a=mpf(2);b=mpf(3)   # a+b=5 < ab=6 ; sandwich = (5,6)
for y in ['4.0','4.9','5.5','6.5','20.0','0.5']:
    y=mpf(y); P=a+b-y; Q=log(a*b/y); q=P/(P-Q)
    inside = (min(a+b,a*b)<y<max(a+b,a*b))
    ok=None
    if 0<q<1:
        ok = abs(A(q,a,b)-y)<mpf('1e-20')
    print("  y=%-5s P=%-9s Q=%-9s q=%-14s inside=%-5s q in (0,1)=%-5s PQ<0=%-5s recovers y=%s"%(
        mp.nstr(y,4),mp.nstr(P,4),mp.nstr(Q,4),mp.nstr(q,10),inside,0<q<1,P*Q<0,ok))
print("--- Cor 4.4 table audit: sigma1=sign(ab-a-b), sigma2=sign(a^b-ab) ---")
rows=[(3,4,'inc'),(0.5,0.5,'V'),(3,0.5,'V'),(4,1.2,'V'),(1.5,3,'flat,down'),(3,1.5,'flat,up'),
      (0.3,5,'dec'),(6,1.1,'V'),(2.5,2.5,'inc'),(10,0.4,'dec'),(1.2,7,'Lambda')]
def sg(x): return '+' if x>0 else ('-' if x<0 else '0')
for a,b,claim in rows:
    a=mpf(a);b=mpf(b)
    s1=sg(a*b-a-b); s2=sg(a**b-a*b)
    print("  (%-5s,%-4s) a+b=%-7s ab=%-7s a^b=%-10s (%s,%s)  doc says: %s"%(
      mp.nstr(a,4),mp.nstr(b,4),mp.nstr(a+b,6),mp.nstr(a*b,6),mp.nstr(a**b,8),s1,s2,claim))
