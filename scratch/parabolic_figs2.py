#!/usr/bin/env python
"""Card e22b8247: figure research/figures/parabolic_limit.png  (Q2 of third_strip.md S10)."""
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np
from mpmath import mp, mpf, lambertw, log, exp, e as E, re
mp.dps = 35
def al(q): return (1-q)/q
def Phi(q,x): return (1-q)*x+q*log(x)
def C(q,a): return al(q)*(a-1)+log(a)
def a_plus(q): A=al(q); return re(lambertw(A*exp(A+1/E))/A)
def Lf(q,a): return re(exp(-lambertw(-C(q,a))))
def lm_(q,a,L): return L*(q*C(q,a)+1-q)/((1-q)*L+q)
def maps(q,a):
    A=al(q); c=Phi(q,a)/q; Pa=Phi(q,a)
    return (lambda y: re(lambertw(A*exp(c*y))/A)), (lambda z: Phi(q,z)/Pa)
def T_att(q,a,hs):
    f,fi=maps(q,a); L=Lf(q,a); lm=lm_(q,a,L)
    n=int(15*log(10)/(-log(lm)))+20
    y=mpf(1)
    for _ in range(n): y=f(y)
    out=[]
    for h in hs:
        z=L+lm**h*(y-L)
        for _ in range(n): z=fi(z)
        out.append(z)
    return out,lm
def T_par(q,hs,n=6000):
    ap=a_plus(q); f,fi=maps(q,ap); c=Phi(q,ap)/q
    a2=1/(2*c*mp.e**2); a3=1/(2*c**2*mp.e**4)-1/(3*c*mp.e**3); beta=1-a3/a2**2
    def Th(z,g): return -1/(a2*z)+beta*log(-z)+g*z
    z0=mpf('-1e-4'); g=mpf(0)
    for _ in range(60):
        F=Th(f(mp.e+z0)-mp.e,g)-Th(z0,g)-1; g2=g+mpf('1e-9')
        d=((Th(f(mp.e+z0)-mp.e,g2)-Th(z0,g2)-1)-F)/mpf('1e-9'); g=g-F/d
    y=mpf(1)
    for _ in range(n): y=f(y)
    zn=y-mp.e; out=[]
    for h in hs:
        tgt=Th(zn,g)+h; z=zn/(1-h*a2*zn)
        for _ in range(60):
            F=Th(z,g)-tgt; dF=1/(a2*z**2)+beta/z+g; dz=F/dF; z=z-dz
            if abs(dz)<abs(z)*mpf(10)**(-30): break
        w=mp.e+z
        for _ in range(n): w=fi(w)
        out.append(w)
    return out,beta

q=mpf('0.5'); ap=a_plus(q)
hs=[mpf(t) for t in np.linspace(-1.4,6,80)]
fig,ax=plt.subplots(1,2,figsize=(12,4.6))
Tp,beta=T_par(q,hs)
for ev,col in [('1e-1','#f1c40f'),('1e-2','#e67e22'),('1e-3','#c0392b')]:
    v,lm=T_att(q,ap-mpf(ev),hs)
    ax[0].plot([float(h) for h in hs],[float(x) for x in v],color=col,lw=1.4,
               label=r'$a=a_+-%s$ ($\lambda=%.4f$)'%(ev,float(lm)))
ax[0].plot([float(h) for h in hs],[float(x) for x in Tp],'k--',lw=2,label=r'parabolic $T_{a_+}$ (Fatou)')
ax[0].axhline(float(mp.e),color='#7f8c8d',lw=.8); ax[0].text(4.2,float(mp.e)+.03,'e',fontsize=9)
ax[0].set_xlabel('h'); ax[0].set_ylabel(r'$T_{0.5}(a,h)$')
ax[0].set_title(r'$q=0.5$: $T_q(a,\cdot)\to T_{a_+}(\cdot)$ as $a\uparrow a_+(q)$')
ax[0].legend(fontsize=8); ax[0].grid(alpha=.25)
eps=[mpf('1e-1'),mpf('1e-2'),mpf('1e-3'),mpf('1e-4'),mpf('1e-5')]
hh=[mpf('0.5'),mpf('1.5'),mpf('2.5')]
Tp2,_=T_par(q,hh)
for j,h in enumerate(hh):
    errs=[]
    for e0 in eps:
        v,_=T_att(q,ap-e0,[h]); errs.append(abs(float(v[0]-Tp2[j])))
    ax[1].loglog([float(x) for x in eps],errs,'o-',lw=1.4,label='h=%.1f'%float(h))
xs=np.array([1e-5,1e-1]); ax[1].loglog(xs,1.5*xs,'k:',lw=1,label=r'slope 1')
ax[1].set_xlabel(r'$\varepsilon=a_+(q)-a$'); ax[1].set_ylabel(r'$|T_q(a,h)-T_{a_+}(h)|$')
ax[1].set_title(r'error is exactly $O(a_+-a)$  (ratio $10.000$/decade)')
ax[1].legend(fontsize=8); ax[1].grid(alpha=.25,which='both')
plt.tight_layout(); plt.savefig('research/figures/parabolic_limit.png',dpi=140)
print('wrote research/figures/parabolic_limit.png  beta=%s'%mp.nstr(beta,10))
