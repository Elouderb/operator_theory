import sys; sys.path.insert(0,'/home/ethos/Math/operator_theory/tests')
from test_third_strip import mp, mpf, log, Phi, PhiInv, f, e_q, a_plus, Lfix, K_of
mp.dps=30
def sgn(x): return 0 if x==0 else (1 if x>0 else -1)
print("--- reproduce two rows of the §5.5 table ---")
for (q,frac,hs) in [('0.4',[mpf('0.15')],['0.25','0.5','0.75','1.5','2.5']),
                    ('0.5',[mpf('0.7')],['0.25','0.5','0.75','1.5','2.5'])]:
    q=mpf(q); lo=e_q(q); hi=a_plus(q)
    for fr in frac:
        a=lo+fr*(hi-lo); h=mpf('1e-7'); Kp=K_of(q+h,a); Km=K_of(q-h,a)
        vals=[(hh,(Kp.T(mpf(hh))-Km.T(mpf(hh)))/(2*h)) for hh in hs]
        print("  q=%s a=%s :"%(mp.nstr(q,3),mp.nstr(a,7)),
              " ".join("%s:%s"%(x,mp.nstr(v,5)) for x,v in vals))
print("--- sign for h<0 across regime (A) ---")
for (q,fr) in [('0.4',mpf('0.15')),('0.4',mpf('0.9')),('0.5',mpf('0.4')),('0.6',mpf('0.9')),('0.5',mpf('0.7'))]:
    q=mpf(q); lo=e_q(q); hi=a_plus(q); a=lo+fr*(hi-lo)
    h=mpf('1e-7'); Kp=K_of(q+h,a); Km=K_of(q-h,a)
    row=[]
    for hh in ['-2.0','-1.0','-0.5','-0.1','0.5','1.5','3.0']:
        try: row.append((hh,sgn((Kp.T(mpf(hh))-Km.T(mpf(hh)))/(2*h))))
        except Exception: row.append((hh,'x'))
    print("  q=%s a=%-9s sign(1-a)=%+d  "%(mp.nstr(q,3),mp.nstr(a,7),sgn(1-a)),
          " ".join("%s:%s"%(x,v) for x,v in row))
print("--- L3 = {a^h = T(a,h)}: extra crossings for h<0 or h>1? ---")
for (q,fr) in [('0.5',mpf('0.7')),('0.5',mpf('0.2')),('0.6',mpf('0.9'))]:
    q=mpf(q); lo=e_q(q); hi=a_plus(q); a=lo+fr*(hi-lo); K=K_of(q,a)
    out=[]
    for hh in ['-2.0','-1.5','-1.0','-0.5','0.5','1.5','2.0','3.0','5.0']:
        try:
            hhm=mpf(hh); out.append((hh, sgn(K.T(hhm)-a**hhm)))
        except Exception: out.append((hh,'x'))
    print("  q=%s a=%-9s sign(T-a^h): "%(mp.nstr(q,3),mp.nstr(a,7)),
          " ".join("%s:%s"%(x,v) for x,v in out))
