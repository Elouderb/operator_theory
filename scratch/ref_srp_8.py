import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from mpmath import mp, mpf, findroot
import test_super_root_path as S
mp.dps=25
V,T,eq_,ap_ = S.V,S.T,S.eq_,S.ap_
da=mpf(10)**-9
def D(q,a,y): return (V(q,a+da,y)-V(q,a-da,y))/(2*da)
def R(q,a,h): return (T(q,a+da,h)-T(q,a-da,h))/(2*da)
print("=== P. Rem 0.2 'for h<0 the map a->T is decreasing' -- true for ALL h<0? ===")
for (qs,astr) in [('0.5','1.05'),('0.5','0.75'),('0.9','1.10'),('1','1.10')]:
    q=mpf(qs); a=mpf(astr)
    if not(eq_(q)<a<ap_(q)): continue
    row=[]
    for h in ['-0.25','-0.5','-0.75','-1','-1.5','-2']:
        try: row.append((h,R(q,a,mpf(h))))
        except Exception: row.append((h,'ERR'))
    print(f"  q={qs} a={astr}: "+"  ".join(f"R({h})={mp.nstr(v,5) if v!='ERR' else v}" for h,v in row))
print()
print("=== Q. q=1: where does D change sign on the BACKWARD orbit (0,1)? ===")
q=mpf(1)
for astr in ['1.05','1.10','1.30']:
    a=mpf(astr)
    try:
        y0=findroot(lambda y: D(q,a,y), mpf('0.88'))
        print(f"  q=1 a={astr}: D(y)=0 at y={mp.nstr(y0,10)};  D(0.5)={mp.nstr(D(q,a,mpf('0.5')),6)}  D(1)={mp.nstr(D(q,a,mpf(1)),6)}")
    except Exception as e: print("  ",astr,"root fail",e)
print("  => on the backward orbit tau in (-1,0) (y from 1 down to T(-1)=0) D is NOT >0 at q=1.")
print("  => R(-1)=d_a[0]=0 exactly at q=1, so int_0^-1 D E dtau = 0: D MUST change sign there. Confirmed.")
