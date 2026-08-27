import sys,os; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from mpmath import mp, mpf, log, exp, diff, lambertw
import test_super_root_path as S
mp.dps = 30
V, T, Lq, eq_, ap_ = S.V, S.T, S.Lq, S.eq_, S.ap_
def D(q,a,y,da=mpf(10)**-10): return (V(q,a+da,y)-V(q,a-da,y))/(2*da)
print("=== D. sign of D(y)=d_a V_a(y) ON THE BACKWARD ORBIT (y<1) ===")
print("  Prop 2.6 hypothesis is stated only for tau>=0 (y>=1) but the parenthetical")
print("  '(and R(h)<0 for h<0)' needs D>0 for tau<0 too.  q=1 forces R(-1)=0 exactly.")
for qs in ['1','0.9','0.5']:
    q=mpf(qs)
    for astr in ['1.05','1.10']:
        a=mpf(astr)
        if not (eq_(q)<a<ap_(q)): continue
        row=[]
        for ystr in ['0.05','0.2','0.4','0.6','0.8','0.95','1.0','1.2']:
            y=mpf(ystr)
            try: row.append((ystr, mp.nstr(D(q,a,y),6)))
            except Exception as ex: row.append((ystr,'ERR'))
        print(f"  q={qs} a={astr}: "+"  ".join(f"D({k})={v}" for k,v in row))
print()
print("=== E. T_q(a,-1) and R(-1) ===")
for qs in ['1','0.9','0.5']:
    q=mpf(qs); a1=mpf('1.05'); a2=mpf('1.12')
    if not (eq_(q)<a2<ap_(q)): a2=mpf('1.10')
    t1=S.fiq(q,a1,mpf(1)); t2=S.fiq(q,a2,mpf(1))
    kt1=T(q,a1,-1); kt2=T(q,a2,-1)
    print(f"  q={qs}: f^-1(1) at a={a1}: {mp.nstr(t1,12)}, at a={a2}: {mp.nstr(t2,12)}  decreasing={t2<t1}")
    print(f"         Koenigs T(a,-1): {mp.nstr(kt1,12)}, {mp.nstr(kt2,12)}  agree={abs(kt1-t1)<mpf(10)**-15}")
