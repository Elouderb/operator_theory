import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from test_third_strip import mp, mpf, log, exp, Phi, PhiInv, f, e_q, a_plus, Lfix, K_of, E, lambertw
mp.dps=30
def A(q,a,b):
    al=(1-q)/q; s=Phi(q,a)+Phi(q,b); return mp.re(lambertw(al*exp(s/q))/al)
# (A) branch-freeness is exactly q in (0,1)
print("--- Thm 6.4(1): is the identity still satisfied for the inadmissible rational q? ---")
a=mpf(2);b=mpf(3);y=mpf('6.5'); P=a+b-y; Q=log(a*b/y); q=P/(P-Q)
print("  q=%s  Phi_q(y)-Phi_q(a)-Phi_q(b) = %s   but A_q(a,b) (principal W) = %s != y=%s"%(
  mp.nstr(q,10), mp.nstr(Phi(q,y)-Phi(q,a)-Phi(q,b),4), mp.nstr(A(q,a,b),10), mp.nstr(y,4)))
# (B) extended sign scan, extreme a,b
def sgn(x): return 0 if x==0 else (1 if x>0 else -1)
bad=0;n=0
for la in range(-8,9):
  for lb in range(-8,9):
    a=mpf(2)**la; b=mpf(2)**lb
    for q in [mpf('0.01'),mpf('0.5'),mpf('0.99')]:
        n+=1
        y=A(q,a,b); v=(y-(a+b))/(q*((1-q)+q/y))
        if sgn(v)!=sgn(a*b-a-b) and abs(v)>mpf('1e-22'): bad+=1; print("  strip1 FAIL",la,lb,q)
        y2=PhiInv(q,b*Phi(q,a)); v2=(y2-a*b)/(q*((1-q)+q/y2))
        if sgn(v2)!=sgn(a**b-a*b) and abs(v2)>mpf('1e-22'): bad+=1; print("  strip2 FAIL",la,lb,q)
print("--- extreme-range sign scan (a,b in 2^[-8,8]): %d samples, %d failures ---"%(n,bad))
# (C) 2[r]2 = 4 across [1,3]
mx=mpf(0)
for k in range(1,10):
    q=mpf(k)/10
    mx=max(mx,abs(A(q,mpf(2),mpf(2))-4),abs(PhiInv(q,2*Phi(q,mpf(2)))-4))
print("--- Cor 2.3: max |2[r]2 - 4| over r in (1,3) = %s ---"%mp.nstr(mx,4))
# (D) third strip: sign for h<0 (domain (h_min,inf) when 1<a<a_+)
print("--- §5.5 sign claim: what happens for h<0 ? ---")
for (q,a) in [('0.5','1.15'),('0.5','0.8'),('0.6','1.17647')]:
    q=mpf(q); a=mpf(a); h=mpf('1e-7')
    Kp=K_of(q+h,a); Km=K_of(q-h,a)
    out=[]
    for hh in ['-0.5','-0.25','0.5','1.5','2.5']:
        hh=mpf(hh)
        try:
            d=(Kp.T(hh)-Km.T(hh))/(2*h); out.append((hh,d))
        except Exception as ex: out.append((hh,'ERR'))
    print("  (q,a)=(%s,%s) sign(1-a)=%+d :"%(mp.nstr(q,3),mp.nstr(a,6),sgn(1-a)),
          "  ".join("h=%s: %s"%(mp.nstr(x,4),mp.nstr(v,6) if v!='ERR' else v) for x,v in out))
