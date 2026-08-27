from mpmath import mp, mpf, mpmathify, log, exp, findroot, diff
mp.dps = 90
def PHI(q,y): return (1-q)*y + q*log(y)
from mpmath import lambertw
def PHIinv(q,u,y0=None):
    q=mpf(q)
    if q==1: return exp(u)
    c=(1-q)/q
    return lambertw(c*exp(u/q)).real/c
def Q(q,s):  return log(PHIinv(q,exp(s)))
def Qp(q,s):
    y=PHIinv(q,exp(s)); return PHI(q,y)/((1-q)*y+q)
def setup(q,L):
    q=mpf(q); L=mpf(L)
    Pha = PHI(q,L)/L; tau = log(Pha); ss = log(PHI(q,L))
    lam = PHI(q,L)/((1-q)*L+q)
    return q,L,tau,ss,lam
def Qderivs_closed(q,y):
    Ph=PHI(q,y); g=(1-q)*y+q; N=(1-q)*(2-log(y))+q/y
    P0=Ph/g; P1=q*N/g**2; P2=q/g**2*(-g/y**2-2*(1-q)*N/g)
    m=y*Ph/g; mp_=1+q*Ph/g**2
    return P0, m*P1, m*(mp_*P1+m*P2)
# --- (a) Lemma 1.6: Q'', Q''' vs numerical derivatives of Q(s)
print("Lemma 1.6  Q'',Q''' closed vs mp.diff of Q(s):")
for q,y in [(0.5,1.3),(0.9,1.7),(0.3,2.2),(1.0,1.9)]:
    q=mpf(q); y=mpf(y); s=log(PHI(q,y))
    c=Qderivs_closed(q,y)
    nd=[diff(lambda t: Q(q,t), s, k) for k in (1,2,3)]
    print(f"  q={float(q)} y={float(y)}: rel err {[float(abs((c[i]-nd[i])/nd[i])) for i in range(3)]}")

# --- (b) Prop 1.1: v via product limit; v' = lnlam - v*rho ; and Julia eq check
def orbit(q,L,s,n):
    _,_,tau,ss,lam = setup(q,L)
    ss=mpf(ss); out=[]; sk=mpf(s)
    for k in range(n):
        y=PHIinv(q,exp(sk)); p,q2,q3 = Qderivs_closed(mpf(q),y)
        out.append((sk,p,q2,q3)); sk = log(y)+tau
    out.append((sk,None,None,None)); return out,ss,lam
def v_and_vp(q,L,s,n=None):
    if n is None:
        lam0=setup(q,L)[4]; n=min(6000,int(40*2.302585/(-float(log(lam0))))+5)
    ob,ss,lam = orbit(q,L,s,n)
    Pi=mpf(1); rho=mpf(0)
    for k in range(n):
        rho += ob[k][2]/ob[k][1]*Pi
        Pi *= ob[k][1]
    u=ob[n][0]-ss
    v = log(lam)*u/Pi
    return v, log(lam)-v*rho, lam, ss
print("\nProp 1.1  v (limit) & v'=lnlam-v*rho  vs  numerical d/ds of v, and Julia v(H)=Q'v:")
for q,L,s_off in [(0.5,1.6,-0.3),(0.9,1.2,-0.1),(0.3,2.4,-0.5),(1.0,2.0,-0.4)]:
    _,_,tau,ss,lam = setup(q,L); s = ss + mpf(s_off)
    v,vp,lam,ss = v_and_vp(q,L,s)
    vnum = diff(lambda t: v_and_vp(q,L,t)[0], s)
    Hs = Q(mpf(q),s)+tau
    vH,_,_,_ = v_and_vp(q,L,Hs)
    print(f"  q={q} L={L}: v={float(v):.10g} v'rel={float(abs((vp-vnum)/vnum)):.2e} "
          f"Julia rel={float(abs((vH-Qp(mpf(q),s)*v)/vH)):.2e}")

# --- (c) Thm 1.4: eps''(s*) closed form vs 2nd numerical derivative of eps
print("\nThm 1.4  eps''(s*) closed form vs numerical:")
for q,L in [(0.5,1.6),(0.9,1.2),(0.3,2.4),(1.0,2.0),(0.7,1.9)]:
    qq,LL,tau,ss,lam = setup(q,L)
    Dst = -log(lam)/(1-lam)
    _,Q2s,Q3s = Qderivs_closed(qq,LL)
    closed = Dst/(1+lam)*(Q3s*(1-lam)+Q2s**2*(2*lam-1)/lam)
    def eps(t):
        Hs = Q(qq,t)+tau
        return Dst*(Qp(qq,t)-1) - v_and_vp(q,L,Hs)[1]
    num = diff(eps, ss, 2, h=mpf(10)**-12)
    print(f"  q={q} L={L} lam={float(lam):.6f}: closed={float(closed):.12g} num={float(num):.12g} rel={float(abs((closed-num)/num)):.2e}")

# --- (d) Thm 2.1:  D = -v * B_inf   vs central difference of v_tau in tau
def L_of(q,tau):
    q=mpf(q); return findroot(lambda L: PHI(q,L)/L - exp(tau), mpf('1.5'))
def v_tau(q,tau,s,n):
    q=mpf(q); L=L_of(q,tau); ss=log(PHI(q,L)); lam=PHI(q,L)/((1-q)*L+q)
    sk=mpf(s); Pi=mpf(1)
    for k in range(n):
        y=PHIinv(q,exp(sk)); Pi*=Qderivs_closed(q,y)[0]; sk=log(y)+tau
    return log(lam)*(sk-ss)/Pi
def Binf(q,L,s,n):
    qq,LL,tau,ss,lam = setup(q,L)
    Dst=-log(lam)/(1-lam); dss=1/(1-lam)
    _,Q2s,_ = Qderivs_closed(qq,LL); lamdot=Q2s*dss
    sk=mpf(s); d=mpf(0); S=mpf(0)
    for k in range(n):
        y=PHIinv(qq,exp(sk)); p,q2,_=Qderivs_closed(qq,y)
        S += q2*d/p; d = p*d+1; sk = log(y)+tau
    return S-(d-dss)/(sk-ss)-lamdot/(lam*log(lam))
print("\nThm 2.1  D=-v*B_inf  vs central difference d/dtau of v_tau:")
for q,L,off,n in [(0.5,1.6,-0.3,120),(0.9,1.2,-0.5,60),(1.0,2.0,-0.4,70),(0.7,1.9,-0.2,140),(0.5,1.6,-1.6,120)]:
    qq,LL,tau,ss,lam=setup(q,L); s=ss+mpf(off)
    v = v_and_vp(q,L,s)[0]
    Dform = -v*Binf(q,L,s,n)
    dl=mpf(10)**-25
    Dnum = (v_tau(q,tau+dl,s,n)-v_tau(q,tau-dl,s,n))/(2*dl)
    print(f"  q={q} L={L} s-s*={off}: D_form={float(Dform):.14g} D_num={float(Dnum):.14g} rel={float(abs((Dform-Dnum)/Dnum)):.2e}")
