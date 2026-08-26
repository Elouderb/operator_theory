import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from ref_s3o_lib import *
mp.dps=30
def Teps(K,eps,h): return K.psiinv(K.lm**h*exp(eps*(cos(2*pi*h)-1))*K.psi(1))
print("=== O. Thm 5.1 window scaling at k=2 (i.e. T^{(3)}), via high-accuracy mpmath.diff ===",flush=True)
print("    claim (line 484): sign kept at eps=(1/4)(|l|/2pi)^{k+1}, lost at 4(|l|/2pi)^{k+1}",flush=True)
for (qs,as_) in [('0.5','0.8'),('0.75','0.9'),('0.5','1.15'),('0.75','1.2')]:
    q,a=mpf(qs),mpf(as_); K=K_of(q,a); l=log(K.lm); sig=mpf(1) if a<1 else mpf(-1)
    for k in (1,2,3):
        base=(abs(l)/(2*pi))**(k+1); want=sig*(-1)**(k+1)
        row=[]
        for mult_ in ['0.25','1','2','4','8','16']:
            eps=mpf(mult_)*base
            vals=[want*diff(lambda t:Teps(K,eps,t),mpf(hs),k+1) for hs in ['3','3.3','3.7','4.15','5','6.5']]
            row.append((mult_,min(vals)>0))
        # also T_q itself
        vq=[want*diff(K.T,mpf(hs),k+1) for hs in ['3','3.3','3.7','4.15','5','6.5']]
        print(f"  ({qs},{as_}) k={k} base=(|l|/2pi)^{k+1}={mp.nstr(base,4)}  T_q sign ok={min(vq)>0}  "
              +"  ".join(f"{m_}x:{'KEEP' if okk else 'LOST'}" for m_,okk in row),flush=True)
