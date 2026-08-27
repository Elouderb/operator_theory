import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from test_third_strip import mp, mpf, log, exp, e_q, a_plus, K_of, findroot, E
mp.dps=25
def sgn(x): return 0 if x==0 else (1 if x>0 else -1)
# (1) conjecture: sign dqT = sign(T - a^h) on regime (A)?
bad=0; n=0
for qs in ['0.3','0.5','0.7','0.85']:
  q=mpf(qs); lo=e_q(q); hi=a_plus(q)
  for fr in ['0.1','0.3','0.55','0.8','0.95']:
    a=lo+mpf(fr)*(hi-lo); h=mpf('1e-7')
    Kp=K_of(q+h,a); Km=K_of(q-h,a); K0=K_of(q,a)
    for hh in ['-1.5','-0.7','0.2','0.6','0.9','1.3','2.2','4.0']:
      hh=mpf(hh)
      try:
        d=(Kp.T(hh)-Km.T(hh))/(2*h); g=K0.T(hh)-a**hh; n+=1
        if abs(d)>mpf('1e-9') and sgn(d)!=sgn(g):
            bad+=1; print("  MISMATCH q=%s a=%s h=%s d=%s g=%s"%(qs,mp.nstr(a,6),hh,mp.nstr(d,4),mp.nstr(g,4)))
      except Exception: pass
print("--- conjecture sign(dqT)=sign(T-a^h): %d samples, %d mismatches ---"%(n,bad))
# (2) integer-h branches of L3: a^^(h-1) = h
def tet(a,n):
    y=a
    for _ in range(n-1): y=a**y
    return y
print("--- L3 integer-h branches: solve a^^(h-1)=h ---")
print("  e^(1/e) =", mp.nstr(exp(1/E),10))
for h in [2,3,4,5]:
    r=findroot(lambda a: tet(a,h-1)-h, mpf('1.8') if h>2 else mpf('2.0'))
    print("   h=%d : a=%s   a>e^(1/e)? %s   (check a[3]h=%s, a[4]h=%s)"%(
        h, mp.nstr(r,15), r>exp(1/E), mp.nstr(r**h,10), mp.nstr(tet(r,h),10)))
