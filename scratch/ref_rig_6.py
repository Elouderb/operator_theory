import sys; sys.path.insert(0,'scratch')
from ref_rig_common import *
from mpmath import mp, mpf, lambertw, exp, log, e
mp.dps=30
def psi(r,q):
    al=(1-q)/q
    return (lambertw(al*exp(r/q))/al).real
for q in ['0.25','0.5','0.75']:
    q=mpf(q)
    for r in ['-30','-5','-0.5','0.5','1.0','2.0','3.0']:
        r=mpf(r); p=psi(r,q)
        w  = (r-p)/q
        dw = (1-1/((1-q)+q/p))/q     # w'(r) = (1-psi')/q, psi'=1/Phi_q'(psi)
        T  = r*dw - w
        Tclosed = p*(1-log(p))/((1-q)*p+q)
        print('q=%s r=%s  T=%s  closed=%s  diff=%s'%(mp.nstr(q,3),mp.nstr(r,4),mp.nstr(T,8),mp.nstr(Tclosed,8),mp.nstr(T-Tclosed,3)))
    print('  Phi_q(e)=',mp.nstr((1-q)*e+q,10))
