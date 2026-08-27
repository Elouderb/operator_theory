import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from mpmath import mp, mpf, lambertw, log, exp
from test_third_strip import Phi, e_q, a_plus, Lfix, mult
mp.dps = 30
print("=== A. window/endpoints (file's quoted values) ===")
for qs in ['0.2','0.5','0.8','0.9']:
    q=mpf(qs); ap=a_plus(q)
    print(f" q={qs:4} e_q={mp.nstr(e_q(q),10)} a_+={mp.nstr(ap,10)} L(a_+)={mp.nstr(Lfix(q,ap),12)} lam(a_+)={mp.nstr(mult(q,ap),6)}")
print(" q=1: e_1=1  a_+=e^(1/e)=",mp.nstr(exp(1/exp(1)),12)," L=e=",mp.nstr(exp(1),12))
print("=== B. Thm 1.2 indexing (q=1) ===")
def N(n,t):
    v=t
    for _ in range(n): v=t*exp(v)
    return v
for astr in ['1.1','1.2','1.35']:
    a=mpf(astr); t=log(a); tow=a; row=[]
    for n in range(1,5):
        row.append(mp.nstr(log(tow)-N(n-1,t),5)); tow=a**tow
    print(f"  a={astr}: ln(a^^n)-N_(n-1)(t), n=1..4:", row)
print("  N_1(t)-t e^t =", mp.nstr(N(1,mpf('0.3'))-mpf('0.3')*exp(mpf('0.3')),5))
print("  sroot_2(4)=exp(W(ln4)) =", mp.nstr(exp(lambertw(log(4)).real),15))
print("=== C. Thm 1.3 ===")
for tstr in ['0.05','0.2','0.36787944117']:
    t=mpf(tstr); v=t
    for _ in range(6000): v=t*exp(v)
    print(f"  t={tstr}: N_inf={mp.nstr(v,12)} -W0(-t)={mp.nstr(-lambertw(-t).real,12)} Te^-T-t={mp.nstr(v*exp(-v)-t,4)} T<=1:{v<=1+mpf(10)**-20}")
print("  W_{-1} branch at t=0.2: -W_{-1}(-0.2)=", mp.nstr(-lambertw(-mpf('0.2'),-1).real,10), "(>1: NOT the tower limit -> branch choice matters)")
for ystr in ['1.2','2','2.71828182845904523536']:
    y=mpf(ystr); a=y**(1/y); v=a
    for _ in range(8000): v=a**v
    print(f"  y={ystr[:8]}: a=y^(1/y)={mp.nstr(a,12)} tower={mp.nstr(v,12)} err={mp.nstr(v-y,4)}")
print("  y^(1/y) at y=1/e:",mp.nstr((1/exp(1))**exp(1),12)," e^-e:",mp.nstr(exp(-exp(1)),12))
