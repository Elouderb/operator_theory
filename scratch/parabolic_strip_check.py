from mpmath import mp, mpf, lambertw, log, exp, pi, e as E, re, im, arg
mp.dps = 30
def al(q): return (1-q)/q
def C(q,a): return al(q)*(a-1)+log(a)
def L0(q,a): return exp(-lambertw(-C(q,a)))
print("ratio r = |Im L| / (pi/c),  c=(C+al);  need r<1 for L in the cut-free strip")
for q in ['0.1','0.5','0.9','0.99']:
    q=mpf(q); A=al(q)
    out=[]
    for a in [mpf(2),mpf(10),mpf(100),mpf('1e4'),mpf('1e8'),mpf('1e20'),mpf('1e60')]:
        Cq=C(q,a); L=L0(q,a); r = abs(im(L))*(Cq+A)/pi
        out.append("a=%-6s r=%.6f"%(mp.nstr(a,3),float(r)))
    print(" q=%-5s %s"%(mp.nstr(q,3)," ".join(out)))
print()
print("supremum probe: r as function of |arg L| and al/C   ->  r = |arg L|(1+al/C)/pi")
