#!/usr/bin/env python
"""Card e22b8247: figures research/figures/parabolic_*.png"""
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np
from mpmath import mp, mpf, lambertw, log, exp, e as E, re, im
mp.dps = 25
def al(q): return (1-q)/q
def Phi(q,x): return (1-q)*x+q*log(x)
def C(q,a): return al(q)*(a-1)+log(a) if q<1 else log(a)
def a_plus(q):
    if q==1: return mp.e**(1/mp.e)
    A=al(q); return re(lambertw(A*exp(A+1/E))/A)
def L0(q,a): return exp(-lambertw(-C(q,a)))
def lam(q,a,L): return L*log(a) if q==1 else L*(q*C(q,a)+1-q)/((1-q)*L+q)

fig,ax=plt.subplots(1,2,figsize=(12,5))
cols={'0.5':'#c0392b','0.75':'#e67e22','1':'#2c3e50'}
for qv in ['0.5','0.75','1']:
    q=mpf(qv) if qv!='1' else mpf(1); ap=a_plus(q)
    As=[ap*(1+mpf(t)) for t in np.logspace(-6,1.1,400)]
    Ls=[L0(q,a) for a in As]
    ax[0].plot([float(re(z)) for z in Ls],[float(im(z)) for z in Ls],color=cols[qv],lw=1.8,
               label='q=%s'%qv)
    ax[0].plot([float(re(z)) for z in Ls],[-float(im(z)) for z in Ls],color=cols[qv],lw=1.8,ls=':')
    ax[1].plot([float(a) for a in As],[float(abs(lam(q,a,L0(q,a)))) for a in As],
               color=cols[qv],lw=1.8,label='q=%s'%qv)
# cuts for q=0.5 at a=2 and a=e
for a,st in [(mpf(2),'--'),(mp.e,'-.')]:
    q=mpf('0.5'); c=Phi(q,a)/q; yc=float(mp.pi/c); x0=float((-1-log(al(q)))/c)
    ax[0].plot([x0,3.2],[yc,yc],color='#7f8c8d',ls=st,lw=1.1)
    ax[0].plot([x0,3.2],[-yc,-yc],color='#7f8c8d',ls=st,lw=1.1)
    L=L0(q,a); ax[0].plot(float(re(L)),float(im(L)),'o',ms=6,color='#c0392b')
    ax[0].annotate('a=%.3f'%float(a),(float(re(L)),float(im(L))),textcoords='offset points',
                   xytext=(6,-12),fontsize=8)
ax[0].axhline(0,color='k',lw=.6); ax[0].axvline(0,color='k',lw=.6)
ax[0].plot([float(mp.e)],[0],'k*',ms=11)
ax[0].annotate(r'$L=e$  ($a=a_+$, $\lambda=1$)',(float(mp.e),0),textcoords='offset points',
               xytext=(-120,8),fontsize=9)
ax[0].set_xlim(-0.6,3.2); ax[0].set_ylim(-2.0,2.0)
ax[0].set_xlabel(r'$\mathrm{Re}\,L$'); ax[0].set_ylabel(r'$\mathrm{Im}\,L$')
ax[0].set_title(r'Fixed points $L=e^{-W(-C_q(a))}$ for $a>a_+(q)$;'
                '\n'+r'grey: branch cuts $R_{0},R_{-1}$ of $f_{0.5,a}$ at $a=2$ (--), $a=e$ (-.)')
ax[0].legend(fontsize=9); ax[0].grid(alpha=.25)
ax[1].axhline(1,color='k',lw=.7)
ax[1].set_xscale('log'); ax[1].set_xlabel('a'); ax[1].set_ylabel(r'$|\lambda|$')
ax[1].set_title(r'$|\lambda|=|f_{q,a}\'(L)|>1$: the pair is repelling for all $a>a_+(q)$')
ax[1].legend(fontsize=9); ax[1].grid(alpha=.25)
plt.tight_layout(); plt.savefig('research/figures/parabolic_fixedpoints.png',dpi=140)
print('wrote research/figures/parabolic_fixedpoints.png')
