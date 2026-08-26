import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/scratch')
from ref_s3o_lib import *
mp.dps=60
q,a=mpf('0.99'),mpf('0.999'); K=K_of(q,a); l=log(K.lm)
print("=== M. direct sign change of T_q'' in h at (0.99,0.999)  [a<1, file predicts convex everywhere] ===")
for y in ['6686.7','1e4','1e6','5.4e11','1e3','10','2']:
    yy=mpf(y); h=log(K.psi(yy)/K.psi(1))/l
    T2=diff(lambda t:K.T(t),h,2); T1=diff(lambda t:K.T(t),h)
    print(f"   y={y:8s} -> h={mp.nstr(h,10):14s} T_q(h)={mp.nstr(K.T(h),8):12s} T_q'={mp.nstr(T1,6):12s} T_q''={mp.nstr(T2,8)}")
print("  (T_q''>0 = convex.  A negative value refutes 'T_q convex on all of R' for a<1.)")
