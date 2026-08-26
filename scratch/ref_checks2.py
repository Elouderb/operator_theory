from mpmath import mp, mpf, gamma, log, psi, digamma, exp, pi, cos, sin, lambertw, euler, diff, quad
mp.dps=30
print("=== 4. chi convexity / two roots ===")
def chi(x): return log(gamma(x+1))-log(x)-log(x+1)+log(2)
def chi2(x): return psi(1,x+1)+1/x**2+1/(x+1)**2
print(" chi(1)=",mp.nstr(chi(1),5)," chi(3)=",mp.nstr(chi(3),5))
print(" chi'' min on (0,40):",mp.nstr(min(chi2(mpf(k)/100) for k in range(1,4000)),6))
print(" chi''(x) vs numeric 2nd deriv at 2.0:",mp.nstr(chi2(mpf(2)),10), mp.nstr(diff(chi,mpf(2),2),10))
sgn=[(mpf(k)/10, chi(mpf(k)/10)) for k in [1,5,9,11,20,29,31,50,100]]
print(" sign of chi:", [(float(a), '+' if b>0 else '-') for a,b in sgn])
print("=== 5. transport / unit shift: Prop G(4) increasing on [1,inf) for Fq_eps ===")
q=mpf('0.9'); eps=(1-q)/(4*pi**2)
def F(x): return (1-q)*x*(x-1)/2+q*log(gamma(x))+eps*(cos(2*pi*x)-1)
def Feps(x): # Phi_q o F_eps at x in (-1,inf) equals F(x+1)
    return F(x+1)
print("  Phi_q(F_eps) on [1,inf): monotone? sample derivative F'(x+1):")
bad=[]
for k in range(100,600):
    x=mpf(k)/100  # x>=1
    d=diff(Feps,x)
    if d<=0: bad.append(float(x))
print("   non-increasing points in [1,6]:",bad[:5],"count",len(bad))
bad2=[float(mpf(k)/100) for k in range(1,100) if diff(Feps,mpf(k)/100)<=0]
print("   non-increasing points of Phi_q(F_eps) in (0,1):",bad2[:5],"count",len(bad2))
print("   and f itself on [1,2] (unshifted) decreasing at 1:", mp.nstr(diff(F,mpf(1)),6))
print("=== 6. osc bound Thm F-sc(b) & Prop H4 witness ===")
for q in [mpf('0.5'),mpf('0.9')]:
  for T in [mpf(2),mpf(5),mpf(20)]:
    epsT=q/(8*pi**3*(T+1)**2)
    osc=8*pi**2*epsT
    dT=-q*psi(2,T)
    # check witness is 2-concave on [T,T+1]
    m=max((-(-q*psi(2,T+mpf(k)/1000))+8*pi**3*epsT*sin(2*pi*(T+mpf(k)/1000))) for k in range(0,1001))
    print(f"  q={float(q)} T={float(T)}: osc={mp.nstr(osc,6)} <= delta(T)={mp.nstr(dT,6)} <= q/(T-1)^2={mp.nstr(q/(T-1)**2,6)}; q/T^2={mp.nstr(q/T**2,6)}; max f''' on [T,T+1]={mp.nstr(m,4)}")
print("=== 7. delta bounds q/x^2 <= delta <= q/(x-1)^2 ===")
q=mpf('0.7')
for x in ['1.5','2','5','50']:
    x=mpf(x); print("  x=",x," q/x^2=",mp.nstr(q/x**2,8)," delta=",mp.nstr(-q*psi(2,x),8)," q/(x-1)^2=",mp.nstr(q/(x-1)**2,8))
print("=== 8. sandwich + invariance at 1,3 ===")
for q in ['0.1','0.5','0.9']:
    q=mpf(q); print("  q=",q," Fq(1)=",mp.nstr(Fq1:=((lambda: None)()) if False else 0,3), end=" ")
    def Phinv(s):
        a=(1-q)/q; return lambertw(a*exp(s/q))/a
    def Fq(x): return Phinv((1-q)*x*(x+1)/2+q*log(gamma(x+1)))
    print("Fq(1)=",mp.nstr(Fq(mpf(1)),12)," Fq(3)=",mp.nstr(Fq(3),12)," Fq(2)=",mp.nstr(Fq(2),8),
          " T(2)=3 Gamma(3)=2")
