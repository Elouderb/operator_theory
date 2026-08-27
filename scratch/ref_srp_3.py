import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from mpmath import mp, mpf
import test_super_root_path as S
mp.dps = 30
V,T,Lq,eq_,ap_ = S.V,S.T,S.Lq,S.eq_,S.ap_
def D(q,a,y,da=mpf(10)**-10): return (V(q,a+da,y)-V(q,a-da,y))/(2*da)
print("=== F. THE a<1 HALF OF THE WINDOW (never sampled by test group 3) ===")
print("   for e_q<a<1 the FORWARD orbit from y=1 runs DOWN to L(a)<1.")
for qs in ['0.5','0.9']:
    q=mpf(qs); lo=eq_(q)*mpf('1.02')
    for astr in [str(lo)[:6],'0.75','0.85','0.95','0.99']:
        a=mpf(astr)
        if not (eq_(q)<a<1): continue
        L=Lq(q,a); pts=[L+(1-L)*mpf(k)/6 for k in range(1,7)]
        vals=[D(q,a,y) for y in pts]
        print(f"  q={qs} a={astr}: L={mp.nstr(L,8)}  D on orbit (L,1] = "+
              ", ".join(mp.nstr(v,5) for v in vals)+f"   min={mp.nstr(min(vals),5)}")
        # and R(h) itself for the same a
        da=mpf(10)**-9
        Rs=[( h,(T(q,a+da,mpf(h))-T(q,a-da,mpf(h)))/(2*da)) for h in ['0.25','0.5','1','2','5']]
        print(f"       R(h)=d_a T: "+", ".join(f"h={h}:{mp.nstr(r,5)}" for h,r in Rs))
