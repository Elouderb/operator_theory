from mpmath import mp, mpf, mpc, lambertw, log, exp, sqrt, findroot, pi, e
mp.dps = 40
def Phi(q,x): return (1-q)*x + q*log(x)
def alq(q): return (1-q)/q
def A(q,a,b):  # Phi^{-1}(Phi a + Phi b) via Lambert
    al=alq(q); z=al*exp((Phi(q,a)+Phi(q,b))/q); return lambertw(z)/al
def M(q,a,b):
    al=alq(q); z=al*exp(b*Phi(q,a)/q); return lambertw(z)/al
Lu=lambda a,b: a*b*(a*b-a-b)
Rv=lambda a,b: (b-1)*log(a)-log(b)
out=[]
# 1 lem:intersection  L1 cap L2 = {(2,2)}: solve a+b=ab and a^b=ab
f=lambda b: Lu(b/(b-1),b)-0 if False else None
sols=set()
for b0 in [1.2,1.5,2.0,3.0,5.0,10.0,50.0]:
    try:
        r=findroot(lambda b: Rv(b/(b-1),b), mpf(b0)); 
        if r>1: sols.add(str(mp.nstr(r,12)))
    except Exception as ex: pass
out.append(("L1cap L2 roots on L1 (b>1 branch)", sorted(sols)))
# 2 (4,1/2) witness
out.append(("M_q(4,1/2) at q=.1,.5,.9", [mp.nstr(M(mpf(q),mpf(4),mpf(1)/2),15) for q in ('0.1','0.5','0.9')]))
out.append(("(4,1/2) in L2? a^b-ab", mp.nstr(mpf(4)**(mpf(1)/2)-4*mpf(1)/2,5), "in L1? a+b-ab", mp.nstr(4+mpf(1)/2-2,5)))
# 3 (a2,b2)
a2=mpf('0.363248758186'); b2=mpf('1.296444894727')
out.append(("Lu(a2,b2)",mp.nstr(Lu(a2,b2),12),"Rv(a2,b2)",mp.nstr(Rv(a2,b2),12),"-2(ab-1)^2",mp.nstr(-2*(a2*b2-1)**2,12)))
# refine
g=lambda a: (findroot(lambda b: Lu(a,b)-Rv(a,b), mpf('1.2966')))
try:
    aa=findroot(lambda a: Rv(a, findroot(lambda b: Lu(a,b)-Rv(a,b), mpf('1.2964')))+2*(a*findroot(lambda b: Lu(a,b)-Rv(a,b), mpf('1.2964'))-1)**2, mpf('0.3632'))
    bb=findroot(lambda b: Lu(aa,b)-Rv(aa,b), mpf('1.2964'))
    out.append(("refined a2,b2",mp.nstr(aa,15),mp.nstr(bb,15),"common value",mp.nstr(Rv(aa,bb),12)))
except Exception as ex: out.append(("refine failed",str(ex)))
# 4 C1 witness (1.5, 2.861835089)
aw=mpf('1.5'); bw=findroot(lambda b: Lu(aw,b)-Rv(aw,b), mpf('2.8618'))
out.append(("C1 witness b at a=1.5",mp.nstr(bw,12),"common Lu=Rv",mp.nstr(Lu(aw,bw),8)))
# 5 branch points at (2,3): z_A(q_k) = -1/e ?
a,b=mpf(2),mpf(3); s=a+b; p=a*b
def qk(k): return s/(s+lambertw(-s/(e*p),k))
for k in (0,1,-1,2):
    q=qk(k); al=alq(q); zA=al*p*exp(al*s)
    out.append((f"q_{k}(2,3)",mp.nstr(q,12),"z_A+1/e",mp.nstr(zA+1/mpf(e),5)))
# 6 accumulation ratios at (2,2)
a,b=mpf(2),mpf(2); s=a+b; p=a*b
for k in (1,5,50,200):
    q=qk(k); out.append((f"|q_{k}|/(s/2pi k) at (2,2)", mp.nstr(abs(q)/(s/(2*pi*k)),8)))
# 7 7/3 endpoint: q* at (2,2)
q0=s/(s+lambertw(-s/(e*p),0)); out.append(("q* at (2,2)",mp.nstr(q0,15),"r*=1+q*",mp.nstr(1+q0,15),"7/3",mp.nstr(mpf(7)/3,15)))
# 8 A_{1.5}(2,2) principal vs W_{-1}
q=mpf('0.5'); al=alq(q); zA=al*p*exp(al*s)
out.append(("A_{q=.5}(2,2) principal",mp.nstr(lambertw(zA,0)/al,12),"W_{-1} branch",mp.nstr(lambertw(zA,-1)/al,12)))
q=mpf('0.5')  # r=1.5 means q=0.5
out.append(("check 2[1.5]2 via A",mp.nstr(A(mpf('0.5'),mpf(2),mpf(2)),12)))
# 9 self-root universal: sigma_{1+q}(4)=2
for qq in ('0.2','0.5','0.8'):
    out.append((f"sigma_{{1+{qq}}}(4)",mp.nstr(M(mpf(qq),mpf(4),mpf(1)/2),15)))
# 10 a*_q fold minimum
for qq in ('0.1','0.5','0.9'):
    q=mpf(qq); al=alq(q); astar=lambertw(2*al/e)/(2*al)
    num=findroot(lambda x: 2*(1-q)*x+q*log(x)+q, astar)
    out.append((f"a*_{qq} formula",mp.nstr(astar,15),"numeric argmin",mp.nstr(num,15),"<1/e",str(astar<1/mpf(e))))
for r in out: print(r)
