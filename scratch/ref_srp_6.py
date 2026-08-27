import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from mpmath import mp, mpf
import test_super_root_path as S
mp.dps=30
T,Lq,eq_,ap_ = S.T,S.Lq,S.eq_,S.ap_
print("=== L. Theta^-_q(h) = lim_{a -> e_q+} T_q(a,h):  PROVED h>=1, [NUMERICAL] 0<h<1 ===")
for qs in ['0.5','0.9']:
    q=mpf(qs); eq=eq_(q)
    print(f"  q={qs}  e_q={mp.nstr(eq,12)}")
    for eps in ['1e-2','1e-3','1e-4','1e-6']:
        a=eq*(1+mpf(eps))
        vals={}
        for h in ['0.25','0.5','0.75','1','2']:
            try: vals[h]=T(q,a,mpf(h))
            except Exception as e: vals[h]='ERR'
        print("    a=e_q(1+%s): "%eps + "  ".join(f"T({h})={mp.nstr(v,10)}" for h,v in vals.items()))
print()
print("=== M. Theta^+_q(h) = lim_{a -> a_+-} T_q(a,h): monotone in h?  Theta^+(1)=a_+? ===")
for qs in ['0.5','1']:
    q=mpf(qs); ap=ap_(q)
    for eps in ['1e-3','1e-5']:
        a=ap*(1-mpf(eps))
        row=[(h,T(q,a,mpf(h))) for h in ['0.25','0.5','1','1.5','2','3','10']]
        print(f"  q={qs} a=a_+(1-{eps})={mp.nstr(a,10)}: "+" ".join(f"{h}:{mp.nstr(v,8)}" for h,v in row)+f"  L={mp.nstr(Lq(q,a),8)}")
