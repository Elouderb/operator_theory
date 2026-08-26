"""Referee scratch checks for theorems/characterization.md (adversarial review, 2026-08-25).
Run sections individually; section 3 (high-precision LU solve) takes ~40 s and writes
the coefficient list to the scratchpad, which sections 4-5 reload."""

# scratch_referee_char.py ------------------------------------------------------------
import sys, numpy as np, mpmath as mp
from scipy.special import gammaln
mp.mp.dps = 40
np.set_printoptions(precision=12, suppress=False)

def hdr(s): print("\n" + "="*78 + "\n" + s + "\n" + "="*78)

# ---------------------------------------------------------------- Prop 1 -----
hdr("P1. change of variables z = 1-2/a  :  (a, a/(a-1), a^2/(a-1)) -> (z, -z, (1+z^2)/2)")
for a in [mp.mpf("1.0001"), mp.mpf("1.3"), mp.mpf(2), mp.mpf(5), mp.mpf(1000)]:
    b = a/(a-1); c = a*a/(a-1)
    z = 1-2/a; zb = 1-2/b; zc = 1-2/c
    print("a=%-10s z=%-22s zb+z=%-10.2e  zc-(1+z^2)/2=%.2e  |z|<1: %s"
          % (mp.nstr(a,6), mp.nstr(z,12), float(zb+z), float(zc-(1+z*z)/2), abs(z)<1))
print("a in (0,1] -> z = 1-2/a <= -1 :", [float(1-2/mp.mpf(s)) for s in ["0.1","0.5","1.0"]])
print("locus with a in (0,1): b = a/(a-1) < 0, so (a,b) not in (0,oo)^2 ->",
      [float(mp.mpf(s)/(mp.mpf(s)-1)) for s in ["0.3","0.9"]])
# multiplicity issue in Prop 1(4) at u = 1/2 (z=0 double root)
print("Prop1(4) at u=1/2: root set {0}; sum w/o multiplicity gives D(0), equation needs 2D(0).")

# ---------------------------------------------------------------- Thm 1 ------
hdr("T1. alpha/beta, well-foundedness, generation gaps (Cor 1.2 item 2)")
C  = lambda a: a*a/(a-1)
al = lambda x: (x+mp.sqrt(x*x-4*x))/2
for x in ["4","4.000001","4.1","10","1e3","1e8"]:
    x = mp.mpf(x); a = al(x)
    print("x=%-10s alpha=%-14s x-alpha=%-10s  alpha<x-1:%s  beta in (1,2]:%s  C(alpha)-x=%.1e"
          % (mp.nstr(x,6), mp.nstr(a,10), mp.nstr(x-a,8), a<x-1, 1<x-a<=2, float(C(a)-x)))
lo, hi = mp.mpf("2.5"), mp.mpf("3.5")
gaps=[]; lens=[]
for k in range(600):
    nlo, nhi = C(lo), C(hi)
    gaps.append(float(nlo-hi)); lens.append(float(nhi-nlo)); lo,hi = nlo,nhi
print("gaps: first 6 %s" % [round(g,4) for g in gaps[:6]])
print("gaps: min over 600 generations = %.6f at k=%d ; last = %.6f"
      % (min(gaps), int(np.argmin(gaps)), gaps[-1]))
print("interval lengths: first 4 %s ... limit ~ %.6f" % ([round(l,4) for l in lens[:4]], lens[-1]))
print("lo_600 = %.4g  (generations march to infinity -> locally finite)" % float(lo))
# M = sup_k (alpha^k)' along the orbit
a = mp.mpf("2.5"); prod = mp.mpf(1); ps=[]
for j in range(2000):
    prod *= (1 + 1/(a*(a-2))); ps.append(float(prod)); a = C(a)
print("M = prod_j (1+1/(a_j(a_j-2))) along orbit of 2.5 : %.6f (converged: %.3e)"
      % (ps[-1], ps[-1]-ps[-2]))
a = mp.mpf("3.5"); prod = mp.mpf(1)
for j in range(2000): prod *= (1 + 1/(a*(a-2))); a = C(a)
print("same along orbit of 3.5 : %.6f" % float(prod))

# scratch_referee_char2.py ------------------------------------------------------------
from scipy.special import gammaln
mp.mp.dps = 40
def hdr(s): print("\n" + "="*78 + "\n" + s + "\n" + "="*78)

# ------------------------------------------------- Thm 2 step 4: row sums ----
hdr("T2. row sums of K_{m,j}=C(2j,m)4^{-j}  and odd-tail sums")
J = 4000
j = np.arange(J+1)[None,:]
for M in [0,1,2,3,10]:
    m = np.array([M])[:,None]
    with np.errstate(invalid="ignore"):
        lk = gammaln(2*j+1)-gammaln(m+1)-gammaln(2*j-m+1)-j*np.log(4.0)
    K = np.where(2*j>=m, np.exp(lk), 0.0)
    pred = 1 + (-1.0)**M / 3.0**(M+1)
    print("m=%2d  row sum = %.12f   predicted 1+(-1)^m/3^{m+1} = %.12f" % (M, K.sum(), pred))
# odd tail sum
for M in [0,1,2,3]:
    s = mp.mpf(0)
    for n in range(M, 4000):
        if n % 2 == 1: s += mp.binomial(n,M)*mp.mpf(2)**(-n)
    print("m=%2d  odd-n sum = %.12f   predicted 1-(-1)^m/3^{m+1} = %.12f"
          % (M, float(s), float(1-(-1)**M/mp.mpf(3)**(M+1))))
print("sup_m row sum = 4/3 attained at m=0 ; ||K||_inf = 1.3333 < 2  -> OK")

# ------------------------------------------------- Cor 2.2 weighted l1 -------
hdr("Cor 2.2. R_p(j) = E[(2M+1+A)^p]/(2j+1+A)^p , M~Bin(2j,1/2)")
def Rp(p, A, jmax=4000):
    j = np.arange(jmax+1)
    out = np.empty(jmax+1)
    for i,jj in enumerate(j):
        m = np.arange(2*jj+1)
        lw = gammaln(2*jj+1)-gammaln(m+1)-gammaln(2*jj-m+1)-jj*np.log(4.0)
        w = np.exp(lw)
        out[i] = np.sum(w*np.exp(p*np.log(2*m+1.0+A)))/np.exp(p*np.log(2*jj+1.0+A))
    return out
for p in [1,2,3,4,6,8,12,16,24,32]:
    r = Rp(p, p*p, jmax=400)
    print("p=%2d  A=p^2  sup_j R_p(j) = %.6f   (bound e^{1/2}=1.648721)  argmax j=%d"
          % (p, r.max(), int(np.argmax(r))))
print()
for p in [1,2,3,4,5]:
    r = Rp(p, 0, jmax=60)
    ex = {1: None, 2: 1+2*np.arange(61)/(2*np.arange(61)+1.0)**2,
          3: 1+6*np.arange(61)/(2*np.arange(61)+1.0)**2}.get(p)
    msg = "" if ex is None else "  max|R_p - claimed formula| = %.2e" % np.max(np.abs(r-ex))
    print("p=%2d  A=0    sup_j R_p(j) = %.6f  (>2? %s)%s" % (p, r.max(), r.max()>2, msg))
    if p == 4: print("       R_4(A=0) at j=0,1,2 : %s" % np.round(r[:3],5))

# scratch_referee_char3.py ------------------------------------------------------------
from scipy.special import gammaln
def hdr(s): print("\n" + "="*78 + "\n" + s + "\n" + "="*78)

# --- high precision solve of  2 x_m - sum_j C(2j,m)4^-j x_j = r_m,  y = e_1 ---
mp.mp.dps = 60
J = 220
t0=time.time()
K = mp.zeros(J+1, J+1)
for jj in range(J+1):
    fac = mp.mpf(4)**(-jj)
    for m in range(min(2*jj, J)+1):
        K[m,jj] = mp.binomial(2*jj, m)*fac
A = mp.zeros(J+1, J+1)
for m in range(J+1):
    for jj in range(J+1):
        A[m,jj] = (2 if m==jj else 0) - K[m,jj]
r = mp.zeros(J+1,1); r[0]=mp.mpf(1)/2; r[1]=mp.mpf(1)/2     # y = e_1
x = mp.lu_solve(A, r)
print("solve time %.1fs, J=%d, dps=%d" % (time.time()-t0, J, mp.mp.dps))
doc = ["0.5892836537","0.3429835769","0.0542483836","0.0085406970","0.0032694622"]
hdr("T2 explicit member (y=e_1): c_0,c_2,c_4,c_6,c_8 vs document")
for i,d in enumerate(doc):
    print("c_%d = %s      document: %s   diff %.2e" % (2*i, mp.nstr(x[i],14), d, float(x[i]-mp.mpf(d))))
c = [mp.mpf(0)]*(2*J+2)
for i in range(J+1): c[2*i]=x[i]
c[1]=mp.mpf(1)
S  = sum(c); Salt = sum(((-1)**n)*c[n] for n in range(len(c)))
print("sum c_n = D(1)  = %s   (doc: 2)" % mp.nstr(S,20))
print("sum (-1)^n c_n = D(-1) = %s   (must be 0 => Phi(1)=0)" % mp.nstr(Salt,10))
print("all c_n >= 0 :", all(v>=0 for v in c), "  max c_n =", mp.nstr(max(c),8))
D = lambda z: sum(c[n]*mp.mpf(z)**n for n in range(len(c)))
hdr("T2: functional equation residuals, high precision")
for z in ["0.3","-0.45","0.6","-0.6","0.55","0.81","-0.9","-0.99"]:
    z = mp.mpf(z)
    print("  z=%-7s  D(z)+D(-z)-D((1+z^2)/2) = %.3e" % (mp.nstr(z,5), float(D(z)+D(-z)-D((1+z*z)/2))))
hdr("T2: (F1) for Phi(x)=D(1-2/x)")
Phi = lambda x: D(1-2/mp.mpf(x))
for xx in ["1.05","1.6","2","2.5","4","8","20","1000"]:
    xx=mp.mpf(xx); b=xx/(xx-1); cc=xx*b
    print("  x=%-8s R1 = %.3e   Phi(x)=%s" % (mp.nstr(xx,6), float(Phi(xx)+Phi(b)-Phi(cc)), mp.nstr(Phi(xx),10)))
print("  Phi(1) = D(-1) = %s" % mp.nstr(Phi(mp.mpf(1)+mp.mpf(10)**-30),8))
hdr("T2: is Phi_* itself monotone?  Phi'(x) = D'(z)*2/x^2 ; M = 2 sum n|c_n|")
Msum = 2*sum(n*abs(c[n]) for n in range(len(c)))
print("  M = 2 sum n|c_n| = %s" % mp.nstr(Msum,10))
for p in [1,2,3,4,5,6]:
    print("  sum n^%d |c_n| = %s" % (p, mp.nstr(sum(mp.mpf(n)**p*abs(c[n]) for n in range(1,len(c))),10)))
Dp = lambda z: sum(n*c[n]*mp.mpf(z)**(n-1) for n in range(1,len(c)))
for xx in ["1.0001","1.2","2","5","50"]:
    xx=mp.mpf(xx); z=1-2/xx
    print("  Phi_*'(%s) = %s" % (xx, mp.nstr(Dp(z)*2/xx**2,10)))
np.save("/tmp/claude-1000/-home-ethos-Math-operator-theory/382cb101-464b-4a5e-9427-1b3716382cfc/scratchpad/chp.npy",
        np.array([mp.nstr(v,50) for v in c]))
import pickle
with open("/tmp/claude-1000/-home-ethos-Math-operator-theory/382cb101-464b-4a5e-9427-1b3716382cfc/scratchpad/c.pkl","wb") as f:
    pickle.dump([mp.nstr(v, 45) for v in c], f)

# scratch_referee_char4.py ------------------------------------------------------------
mp.mp.dps = 60
def hdr(s): print("\n" + "="*78 + "\n" + s + "\n" + "="*78)
c = [mp.mpf(s) for s in pickle.load(open("/tmp/claude-1000/-home-ethos-Math-operator-theory/382cb101-464b-4a5e-9427-1b3716382cfc/scratchpad/c.pkl","rb"))]
N = len(c)
hdr("Rem 2.4: coefficient decay fit  log c_{2m} ~ a + b sqrt(2m)")
ms = np.arange(20, 200)
v  = np.array([float(mp.log(c[2*m])) for m in ms])
A  = np.vstack([np.ones_like(ms,dtype=float), np.sqrt(2.0*ms)]).T
coef,*_ = np.linalg.lstsq(A, v, rcond=None)
print("  fit over n=40..398 :  log c_n ~ %.4f + %.4f sqrt(n)" % (coef[0], coef[1]))
ms = np.arange(100, 210)
v  = np.array([float(mp.log(c[2*m])) for m in ms])
A  = np.vstack([np.ones_like(ms,dtype=float), np.sqrt(2.0*ms)]).T
coef2,*_ = np.linalg.lstsq(A, v, rcond=None)
print("  fit over n=200..418:  log c_n ~ %.4f + %.4f sqrt(n)   (doc quotes -2.46)" % (coef2[0], coef2[1]))
print("  => radius of convergence exactly 1 (subexponential decay). Pringsheim (c_n>=0)")
print("     forces z=+1 to be a singular point.")

hdr("Rem 2.4: Taylor coefficients d_k of D at z0, high precision + cancellation audit")
for z0s in ["-0.5","-0.8","0.5"]:
    z0 = mp.mpf(z0s); d=[]; canc=[]
    for k in range(0, 46):
        s = mp.mpf(0); amax = mp.mpf(0)
        for n in range(k, N):
            if c[n]==0: continue
            t = c[n]*mp.binomial(n,k)*z0**(n-k)
            s += t
            if abs(t) > amax: amax = abs(t)
        d.append(s); canc.append(float(amax/abs(s)) if s!=0 else float('inf'))
    ratios = [float(abs(d[k]/d[k+1])) for k in range(len(d)-1)]
    print("  z0=%s : |d_k/d_{k+1}| at k=10,18,24,30,36,42 : %s"
          % (z0s, [round(ratios[k],4) for k in [10,18,24,30,36,42]]))
    print("        dist(z0,-1)=%.3f  dist(z0,+1)=%.3f   worst cancellation |max term|/|sum| = %.2e"
          % (float(abs(z0+1)), float(abs(z0-1)), max(canc)))
    print("        full ratio list k=30..44: %s" % [round(ratios[k],4) for k in range(30,45)])

# scratch_referee_char5.py ------------------------------------------------------------
mp.mp.dps = 60
def hdr(s): print("\n" + "="*78 + "\n" + s + "\n" + "="*78)
c = [mp.mpf(s) for s in pickle.load(open("/tmp/claude-1000/-home-ethos-Math-operator-theory/382cb101-464b-4a5e-9427-1b3716382cfc/scratchpad/c.pkl","rb"))]
N=len(c)
hdr("Rem 2.4 diagnostic is symmetric: |d_k(z0=-1/2)| == |d_k(z0=+1/2)| exactly for k>=2")
def dk(z0,k):
    z0=mp.mpf(z0); s=mp.mpf(0)
    for n in range(k,N):
        if c[n]: s += c[n]*mp.binomial(n,k)*z0**(n-k)
    return s
for k in [0,1,2,3,10,24,40]:
    a,b = dk("-0.5",k), dk("0.5",k)
    print("  k=%2d  d_k(-1/2)=%-26s d_k(+1/2)=%-26s  |a|-|b| = %.2e"
          % (k, mp.nstr(a,12), mp.nstr(b,12), float(abs(a)-abs(b))))
print("  reason: odd part of D is the ENTIRE function c_1 z = z, so D - z is EVEN;")
print("          hence its singular set is symmetric and the ratio test at -1/2 and")
print("          at +1/2 return the SAME radius.  The test therefore cannot tell a")
print("          singularity at z=-1 from the (known, Pringsheim) one at z=+1.")
print()
print("  Correct argument: c_n >= 0 (Neumann, K>=0, r>=0) + radius exactly 1")
print("   => Pringsheim: z=+1 singular for D  => D-z (even) singular at +1")
print("   => D-z singular at -1 => D singular at -1, since z is entire.  QED (given R=1).")

hdr("T4. asymptotic engine  R1[(ln x)^{k+1}/x^k] ~ [k t^{k+1}-(k+1)t^k+1] / x^{k+1}")
for k in [1,2,3,4,5]:
    P = lambda x,k=k: mp.log(x)**(k+1)/x**k
    for X in ["1e6","1e10","1e20"]:
        x=mp.mpf(X); t=mp.log(x); b=x/(x-1); cc=x*b
        got = P(x)+P(b)-P(cc)
        pred= (k*t**(k+1)-(k+1)*t**k+1)/x**(k+1)
        print("  k=%d x=%-6s  R1=%-22s pred=%-22s rel.err=%.3e   R1*x^{k+1}/t^{k+1}=%.6f"
              % (k,X,mp.nstr(got,8),mp.nstr(pred,8),float(abs(got-pred)/abs(pred)),
                 float(got*x**(k+1)/t**(k+1))))
for k,nm in [(-1,"x"),(0,"ln x")]:
    P = lambda x,k=k: mp.log(x)**(k+1)/x**k
    m = max(abs(P(mp.mpf(s))+P(mp.mpf(s)/(mp.mpf(s)-1))-mp.mpf(s)*mp.mpf(s)/(mp.mpf(s)-1)*0
                - P(mp.mpf(s)**2/(mp.mpf(s)-1))) for s in ["1.05","2","5","100"])
    print("  k=%2d (%s): max |R1| = %.2e" % (k,nm,float(m)))

hdr("Cor 3.2 numbers")
t=(3-mp.sqrt(5))/2
print("  t* = %s   f(t*) = (2t-t^2)e^{-2t} = %s   1-f(t*) = %s"
      % (mp.nstr(t,10), mp.nstr((2*t-t*t)*mp.e**(-2*t),10), mp.nstr(1-(2*t-t*t)*mp.e**(-2*t),10)))
P = lambda x: x - mp.log(x)**2/x
lo = min(mp.diff(P,mp.mpf(10)**mp.mpf(k)/7) for k in range(-40,40))
print("  numeric min Phi' over x=10^k/7, k=-40..39 : %s" % mp.nstr(lo,10))
print("  Phi(1e-12)=%s  Phi(1e12)=%s   (bijection onto R)" % (mp.nstr(P(mp.mpf("1e-12")),6), mp.nstr(P(mp.mpf("1e12")),6)))
print("  Cor 3.3 quadratic min at t=1: %s" % mp.nstr(1-mp.mpf("1.152565")+mp.mpf("0.2879"),8))

# scratch_referee_char6.py ------------------------------------------------------------
mp.mp.dps = 30
def hdr(s): print("\n" + "="*78 + "\n" + s + "\n" + "="*78)
C  = lambda a: a*a/(a-1)
Cp = lambda a: (a*a-2*a)/(a-1)**2
def phi(u):
    u=mp.mpf(u)
    if u<=mp.mpf("2.5") or u>=mp.mpf("3.5"): return mp.mpf(0)
    s=(u-3)*2
    return mp.e*mp.e**(-1/(1-s*s))
def phip(u): return mp.diff(phi,u)

hdr("Cor 1.2 : sup|Theta'| per generation and the failure of the 'any lambda' claim")
us = [mp.mpf("2.5")+mp.mpf(i)/400 for i in range(1,400)]
best_neg = []      # (generation, x, Theta'(x))
maxabs_phip = max(abs(phip(u)) for u in us)
print("  ||phi'||_inf = %s" % mp.nstr(maxabs_phip,8))
for k in [0,1,2,3,5,10,20,40]:
    lo=None
    for u in us:
        x=u; prod=mp.mpf(1)
        for j in range(k):
            prod *= Cp(x); x = C(x)
        d = phip(u)/prod
        if lo is None or d < lo[0]: lo=(d,x)
    best_neg.append((k,lo[1],lo[0]))
    print("  generation k=%2d : x=%-16s  min Theta' = %s   (1/(k-th prod) amplification)"
          % (k, mp.nstr(lo[1],10), mp.nstr(lo[0],10)))
kk, xstar, dstar = best_neg[-1]
M = abs(dstar)/maxabs_phip
print("  observed ||Theta'||_inf >= %s ;  M = ||Theta'||/||phi'|| >= %s (doc M ~ 2.513)"
      % (mp.nstr(abs(dstar),8), mp.nstr(M,8)))

eps = mp.mpf("0.999")/(M*maxabs_phip)       # eps < 1/(M ||phi'||) as Cor 1.2 requires
print("  eps = 0.999/(M||phi'||) = %s  (satisfies the corollary's hypothesis)" % mp.nstr(eps,8))
print("  lambda(t) = eps * t * sqrt(1-t):  lambda(0)=lambda(1)=0, |lambda|<=eps, lambda != 0")
print("  Phi_t'(x) = (1-t) + t/x + lambda(t) Theta'(x)")
for t in [mp.mpf("0.9"), mp.mpf("0.99"), mp.mpf("0.999"), mp.mpf("0.9999")]:
    lam = eps*t*mp.sqrt(1-t)
    val = (1-t) + t/xstar + lam*dstar
    print("    t=%-8s lambda=%-14s Phi_t'(x*=%s) = %s   %s"
          % (mp.nstr(t,6), mp.nstr(lam,8), mp.nstr(xstar,8), mp.nstr(val,8),
             "<-- NEGATIVE: not monotone" if val<0 else ""))
print("  (with the corollary's own lambda(t)=eps t(1-t)^2 the same points give:)")
for t in [mp.mpf("0.9"), mp.mpf("0.99"), mp.mpf("0.999")]:
    lam = eps*t*(1-t)**2
    print("    t=%-8s Phi_t' = %s" % (mp.nstr(t,6), mp.nstr((1-t)+t/xstar+lam*dstar,8)))

hdr("Same failure using the DOCUMENT's larger M = 2.513167 (orbit of 2.5)")
Mdoc = mp.mpf("2.513167")
eps2 = mp.mpf("0.999")/(Mdoc*maxabs_phip)
print("  eps = 0.999/(M||phi'||) = %s" % mp.nstr(eps2,8))
for t in [mp.mpf("0.8"), mp.mpf("0.9"), mp.mpf("0.99"), mp.mpf("0.999")]:
    lam = eps2*t*mp.sqrt(1-t)
    val = (1-t) + t/xstar + lam*dstar
    print("    t=%-8s Phi_t'(%s) = %-16s %s" % (mp.nstr(t,6), mp.nstr(xstar,8), mp.nstr(val,8),
          "<-- NEGATIVE" if val<0 else ""))

# scratch_referee_char7.py ------------------------------------------------------------
mp.mp.dps=30
def hdr(s): print("\n" + "="*78 + "\n" + s + "\n" + "="*78)

hdr("S7.3 : entire solutions.  p_n = x(p_{n-1}-p_{n-2}), p_0=2, p_1=x")
x = sp.symbols('x')
p = [sp.Integer(2), x]
for n in range(2, 12): p.append(sp.expand(x*(p[n-1]-p[n-2])))
for n in range(0,9): print("  p_%d = %s" % (n, sp.expand(p[n])))
print("  check p_n = alpha^n + beta^n for alpha+beta=alpha*beta=x at x=7:")
a,b = sp.symbols('a b')
rt = sp.solve(sp.Eq(a**2-7*a+7,0), a)
for n in range(2,7):
    print("    n=%d  p_n(7)=%s   alpha^n+beta^n=%s" % (n, p[n].subs(x,7), sp.nsimplify(sp.simplify(rt[0]**n+rt[1]**n))))
print("  coefficient system  sum_n P_{n,k} c_n = c_k  (P_{n,k}=[x^k]p_n):")
for k in range(0,5):
    terms = [(n, sp.Poly(p[n],x).coeff_monomial(x**k)) for n in range(0, 2*k+2) if sp.Poly(p[n],x).coeff_monomial(x**k)!=0]
    print("    k=%d : %s   (nonzero only for %d <= n <= %d ; doc says k+1..2k after moving c_k)"
          % (k, terms, min(t[0] for t in terms), max(t[0] for t in terms)))
print("  NOTE k=0 gives 2c_0 = c_0 => c_0 = 0, which the doc's 'k>=1' omits.")
print("  NOTE each k contributes ONE equation in the k unknowns c_{k+1}..c_{2k};")
print("       the doc says 'k equations in c_{k+1},...,c_{2k}'.")

hdr("misc")
al = lambda X: (X+mp.sqrt(X*X-4*X))/2
print("  alpha'(x) as x->4+ :", [mp.nstr(mp.diff(al, mp.mpf(4)+mp.mpf(10)**-k),6) for k in [2,4,6,8]])
print("  => sup_x (alpha^k)'(x) over ALL x>=4 is +oo; Cor 1.2(3)'s 'sup_x' must be")
print("     restricted to the orbit/support (as its own proof does).")
print("  compactness radius for L_q on D(0,R): need R^2 > R + 1/4 => R > (1+sqrt2)/2 = %.6f"
      % float((1+mp.sqrt(2))/2))
print("  L2 ranges: a=b^{1/(b-1)}, c=b^{b/(b-1)}")
for bb in ["1.000001","1.5","3","100","1e6"]:
    bb=mp.mpf(bb); aa=bb**(1/(bb-1)); cc=aa*bb
    print("    b=%-10s a=%-14s c=%-14s  a in (1,e)? %s  c in (e,oo)? %s"
          % (mp.nstr(bb,6), mp.nstr(aa,10), mp.nstr(cc,10), 1<aa<mp.e, cc>mp.e))
print("  v(y)=e^y/y minimum at y=1, v(1)=e=%.6f" % float(mp.e))

