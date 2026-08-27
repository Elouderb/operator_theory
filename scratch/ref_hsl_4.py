import sys, os, time
sys.path.insert(0, os.path.abspath('tests'))
from mpmath import mp, mpf, log, exp, e, findroot, diff
import test_third_strip as TS
import test_tetration_derivatives as TD
mp.dps = 20
q=mpf('0.7'); a=mpf('1.2'); d=mpf('1e-5')
S=TD.strip(q,a); Sp=TD.strip(q+d,a); Sm=TD.strip(q-d,a)
V,Vp,Vm=S['V'],Sp['V'],Sm['V']
def dV(t): return (Vp(t)-Vm(t))/(2*d)
def simp(f,lo,hi,n=20):
    h=(hi-lo)/n; s=f(lo)+f(hi)
    for i in range(1,n): s+= (4 if i%2 else 2)*f(lo+i*h)
    return s*h/3
print("== R6 D-representation (V3'') check, q=0.7 a=1.2 ==")
for hs in ['0.5','2','-0.5','0.9']:
    h=mpf(hs); y=S['K'].T(h)
    lhs=(Sp['K'].T(h)-Sm['K'].T(h))/(2*d)
    rhs=V(y)*simp(lambda t: dV(t)/V(t)**2, mpf(1), y, 20)
    print("  h=%5s y=%s  dqT=%s  V*int=%s  relerr=%s"%(hs,mp.nstr(y,10),mp.nstr(lhs,10),mp.nstr(rhs,10),mp.nstr(abs(lhs-rhs)/max(abs(lhs),mpf('1e-30')),4)))
print("== A.10: sign of d_q Upsilon on (0,L) ==")
L=S['L']
prev=None; flips=[]
for i in range(1,40):
    z=L*mpf(i)/40
    val=(Vp(z)/z-Vm(z)/z)/(2*d)
    s=1 if val>0 else -1
    if prev is not None and s!=prev: flips.append(mp.nstr(z,8))
    prev=s
print("  flips at:",flips," first sign=+? ", (Vp(L/40)/(L/40)-Vm(L/40)/(L/40))>0, " last sign=", prev)
