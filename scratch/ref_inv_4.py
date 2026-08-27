import sys; sys.path.insert(0,'tests')
from mpmath import mp, mpf, log, exp, findroot
mp.dps=30
from test_third_strip import al, Phi, PhiInv, f, finv, e_q, a_plus, Lfix, mult, K_of
q=mpf('0.4'); a=mpf('1.7'); b=mpf('1.6'); y=mpf('1.3')
d=f(q,a,f(q,b,y))-f(q,b,f(q,a,y))
print("Thm 4.1 witness (q,a,b,y)=(0.4,1.7,1.6,1.3): diff =", mp.nstr(d,10), " claimed 1.564808e-2")
eq=e_q(q)
print(" limits: M(a,e_q)=",mp.nstr(PhiInv(q,eq*Phi(q,a)),12)," M(b,e_q)=",mp.nstr(PhiInv(q,eq*Phi(q,b)),12))
print()
print("Cor 4.6 numerics, q=0.4, b=2")
for astr in ['1.02','1.05']:
    A=mpf(astr); K=K_of(q,A); ab=K.T(mpf(2))
    La=Lfix(q,A); Lab=Lfix(q,ab)
    print(" a=%s: a_b=%.7f L_a=%.7f L_{a_b}=%.7f  a_+=%.7f  L_a<a_+? %s"%(astr,ab,La,Lab,a_plus(q),La<a_plus(q)))
    K2=K_of(q,ab)
    for c in [2,3]:
        v=K2.T(mpf(c)); print("    T(a_b,%d)=%.9f  > L_a? %s"%(c,v,v>La))
    # solve T(A,g)=T(ab,2)
    tgt=K2.T(mpf(2))
    g=findroot(lambda h: K.T(h)-tgt, mpf(5))
    print("    g(2,2) =", mp.nstr(g,10))
