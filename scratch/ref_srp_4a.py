import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from mpmath import mp, mpf, diff
import test_super_root_path as S
mp.dps = 25
V,fq = S.V,S.fq
def D(q,a,y,da=mpf(10)**-10): return (V(q,a+da,y)-V(q,a-da,y))/(2*da)
q=mpf('0.5'); a=mpf('1.05'); da=mpf(10)**-10
print("=== G. claimed 'Julia propagation'  D(f(y)) = f'(y)D(y) - V'(f(y))  (Thm 2.8 remark) ===")
for ystr in ['1.0','1.1']:
    y=mpf(ystr); fy=fq(q,a,y)
    fp   = diff(lambda z: fq(q,a,z), y)
    d_af = (fq(q,a+da,y)-fq(q,a-da,y))/(2*da)
    d_afp= (diff(lambda z: fq(q,a+da,z), y)-diff(lambda z: fq(q,a-da,z), y))/(2*da)
    Vp_fy= diff(lambda z: V(q,a,z), fy)
    lhs=D(q,a,fy); print(f"  y={ystr}: f(y)={mp.nstr(fy,8)}  D(f(y))={mp.nstr(lhs,10)}")
    print(f"     FILE  f'D - V'(f) = {mp.nstr(fp*D(q,a,y)-Vp_fy,10)}")
    print(f"     CORR  f'D + (d_a f')V - V'(f)(d_a f) = {mp.nstr(fp*D(q,a,y)+d_afp*V(q,a,y)-Vp_fy*d_af,10)}")
    print(f"     pieces: f'={mp.nstr(fp,6)} d_a f={mp.nstr(d_af,6)} d_a f'={mp.nstr(d_afp,6)} V(y)={mp.nstr(V(q,a,y),6)} V'(f(y))={mp.nstr(Vp_fy,6)}")
