"""Adversarial referee numerics for theorems/third_strip.md."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'scratch'))
from mpmath import mp, mpf, mpc, log, exp, lambertw, findroot, e as E, diff, pi
mp.dps = 40
from strip3 import (al, Phi, PhiInv, f, e_q, C, a_plus, a_minus, L_minus, Lfix,
                    lam, mult, finv, Koenigs, KoenigsGen, regular_tetration)

def hdr(s): print("\n=== " + s + " ===")

# --- A. a_+(q) < e for all q, and monotonicity ---
hdr("A. a_+(q) vs e; monotone?")
qs = [mpf(x) for x in ['1e-6','1e-3','0.01','0.1','0.25','0.5','0.75','0.9','0.99','0.999','0.999999']]
prev = None
mono = True
for q in qs:
    ap = a_plus(q)
    if prev is not None and ap <= prev: mono = False
    prev = ap
    print(f"  q={mp.nstr(q,7):>10}  a_+={mp.nstr(ap,12):<16} a_+<e? {ap < E}  C_q(a_+)-1/e={mp.nstr(C(q,ap)-1/E,3)}")
print("  a_+ increasing in q on this grid:", mono, "   e^(1/e)=", mp.nstr(E**(1/E),10))

# --- B. Prop 5.1 numerics claim at q=1e-3 ---
hdr("B. Prop 5.1 numeric claim (file says discrepancy 3.7e-10 ~ 0.37 q^2)")
q = mpf('1e-3')
ap = a_plus(q); approx = 1 + q/(E*(1-q))
d = approx - ap
print("  a_+(1e-3)      =", mp.nstr(ap, 15))
print("  1+q/(e(1-q))   =", mp.nstr(approx, 15))
print("  discrepancy    =", mp.nstr(d, 6), "   d/q^2 =", mp.nstr(d/q**2, 6))
for qq in [mpf('1e-2'), mpf('1e-3'), mpf('1e-4')]:
    dd = 1 + qq/(E*(1-qq)) - a_plus(qq)
    print(f"   q={mp.nstr(qq,3)}: disc={mp.nstr(dd,6)}  disc/q^2={mp.nstr(dd/qq**2,6)}")

# --- C. Lemma 2.1(3): L_2 > e, 1 in J, near the a_+ boundary ---
hdr("C. Lemma 2.1(3): L in (1,e), L_2 > e (so 1 < L_2)")
for (q,a) in [(mpf('0.5'),mpf('1.15')), (mpf('0.25'),mpf('1.05')), (mpf('0.75'),mpf('1.25'))]:
    c = C(q,a); L1 = mp.re(exp(-lambertw(-c))); L2 = mp.re(exp(-lambertw(-c,-1)))
    print(f"  q={q} a={a}: C={mp.nstr(c,8)} L={mp.nstr(L1,10)} L2={mp.nstr(L2,10)} L2>e:{L2>E} lam(L2)={mp.nstr(lam(q,L2),8)}")
# right at the edge
q = mpf('0.5'); a = a_plus(q)*(1-mpf('1e-8'))
c = C(q,a); L1 = mp.re(exp(-lambertw(-c))); L2 = mp.re(exp(-lambertw(-c,-1)))
print(f"  near boundary q=0.5 a=(1-1e-8)a_+: L={mp.nstr(L1,12)} L2={mp.nstr(L2,12)} both ~ e={mp.nstr(E,12)}; 1<L2: {L2>1}")

# --- D. Prop 2.5 numerics (group 4b) at (0.5,1.15) ---
hdr("D. Prop 2.5 numerics at (q,a)=(0.5,1.15)")
q, a = mpf('0.5'), mpf('1.15')
K = Koenigs(q, a, N=30, tol=mpf('1e-3'))
psi1 = K.psi(mpf(1)); eq = e_q(q); psieq = K.psi(eq)
he = log(psieq/psi1)/log(K.lm)
print("  L        =", mp.nstr(K.L, 9), " (file 1.5811636)")
print("  lambda   =", mp.nstr(K.lm, 9), " (file 0.7900796)")
print("  psi(1)   =", mp.nstr(psi1, 9), " (file -0.4509130)")
print("  psi(e_q) =", mp.nstr(psieq, 9), " (file -0.6619640)")
print("  h_e      =", mp.nstr(he, 10), " (file -1.6294631);  h_min =", mp.nstr(he-1,10))
print("  T(h_e)-e_q =", mp.nstr(K.T(he)-eq, 5))
print("  psi(0+) limit lam^-1 psi(e_q) =", mp.nstr(psieq/K.lm, 10),
      " vs psi(1e-12) =", mp.nstr(K.psi(mpf('1e-12')), 10))

# --- E. Prop 7.1: f'(1)<1 on all of regime A; corner formula & the quoted corner numbers ---
hdr("E. Prop 7.1  f'(1)=Phi(a)/Phi'(a) < 1 for all a in (e_q,a_+)")
worst = mpf(-10)
for q in [mpf('0.05'),mpf('0.25'),mpf('0.5'),mpf('0.75'),mpf('0.95'),mpf('0.999')]:
    ap = a_plus(q); eq = e_q(q); m = mpf(-10)
    for i in range(1,200):
        a = eq + (ap-eq)*mpf(i)/200
        v = Phi(q,a)/(1-q+q/a)
        m = max(m, v)
    print(f"  q={mp.nstr(q,5):>8}  sup_a f'(1) over (e_q,a_+) ~ {mp.nstr(m,10)}   (<1: {m<1})")
    worst = max(worst, m)
print("  overall sup:", mp.nstr(worst,10))
print("  limit at a=a_+:", [ (mp.nstr(q,4), mp.nstr(Phi(q,a_plus(q))/(1-q+q/a_plus(q)),10)) for q in [mpf('0.5'),mpf('0.99')] ])

hdr("E2. corner jumps  (a-1) (f^{n-1})'(a) (f'(1)-1)  vs file's +0.149,+0.037,+0.009 / -0.047,-0.033,-0.025")
def corner(q,a,n):
    fp1 = Phi(q,a)/(1-q+q/a)
    # (f^{n-1})'(a) by chain rule along the orbit a, f(a), ...
    d = mpf(1); z = a
    for _ in range(n-1):
        d *= Phi(q,a)/(1-q+q/f(q,a,z)); z = f(q,a,z)
    return (a-1)*d*(fp1-1)
for (q,a) in [(mpf('0.5'),mpf('0.8')), (mpf('0.5'),mpf('1.15'))]:
    print(f"  (q,a)=({q},{a}):", [mp.nstr(corner(q,a,n),6) for n in (1,2,3)])

# --- F. Remark 7.1 numerics: T_lin not convex on (-1,0) ---
hdr("F. T_lin'' at h=-0.7, (q,a)=(0.5,0.8)   file: -0.078")
q,a = mpf('0.5'), mpf('0.8')
Tlin = lambda h: Phi(q, 1+(h+1)*(a-1))/Phi(q,a)   # on [-1,0]
print("  T_lin''(-0.7) =", mp.nstr(diff(Tlin, mpf('-0.7'), 2), 6))

# --- G. Remark 5.4: d^2/dh^2 ln T_q at h=-3, (q,a)=(0.5,0.8)  file: -0.091 ---
hdr("G. Rem 5.4(ii): ln T_q convex on [0,2] but not at h=-3")
K = Koenigs(mpf('0.5'), mpf('0.8'), N=30, tol=mpf('1e-3'))
for h in [mpf('-3'), mpf('0'), mpf('1'), mpf('2')]:
    print(f"  h={h}: (ln T_q)'' =", mp.nstr(diff(lambda t: log(K.T(t)), h, 2), 6))

# --- H. Theorem 4.5 rate:  T_q - T_1 = O(1-q), slope at h=0.5 ---
hdr("H. Thm 4.5 / Rem 4.6: (T_q(0.5)-T_1(0.5))/(1-q)   file: -0.117 (a=1.2), -0.133 (a=1.4)")
for a in [mpf('1.2'), mpf('1.4')]:
    R = regular_tetration(a, N=30); R.tol = mpf('1e-3')
    T1 = R.T(mpf('0.5'))
    for q in [mpf('0.99'), mpf('0.999'), mpf('0.9999')]:
        Kq = Koenigs(q, a, N=30, tol=mpf('1e-3'))
        print(f"  a={a} q={q}: (T_q-T_1)/(1-q) =", mp.nstr((Kq.T(mpf('0.5'))-T1)/(1-q), 8))
    # also check h<0 (the (-1,0) part of the claimed domain)
    q = mpf('0.999'); Kq = Koenigs(q, a, N=30, tol=mpf('1e-3'))
    for h in [mpf('-0.5'), mpf('-0.9'), mpf('-0.99')]:
        print(f"    a={a} q=0.999 h={h}: T_q={mp.nstr(Kq.T(h),10)} T_1={mp.nstr(R.T(h),10)} diff/(1-q)={mp.nstr((Kq.T(h)-R.T(h))/(1-q),6)}")

# --- I. Regime (B): basin, 1 in J, phase, group-8 numbers ---
hdr("I. Regime (B) q=0.5: a in (a_-, e_q); basin structure and group-8 numbers")
q = mpf('0.5'); am = a_minus(q); eq = e_q(q)
print("  a_-(q)=", mp.nstr(am,10), " e_q=", mp.nstr(eq,10))
for a in [mpf('0.05'), mpf('0.2'), mpf('0.4'), mpf('0.55')]:
    L = Lfix(q,a); lm = lam(q,L)
    # forward orbit of 1 under f: does it converge to L (is 1 in the basin)?
    z = mpf(1)
    for _ in range(400): z = f(q,a,z)
    print(f"  a={a}: L={mp.nstr(L,8)} lam={mp.nstr(lm,8)} orbit(1)_400={mp.nstr(z,10)} ->L? {abs(z-L)<mpf('1e-20')}")
a = mpf('0.2'); K = Koenigs(q, a, N=30, tol=mpf('1e-3'))
psi1 = K.psi(mpf(1)); rho = -K.lm
print("  a=0.2: L=", mp.nstr(K.L,8), "(file 0.39039)  psi(1)=", mp.nstr(psi1,8), " >0:", psi1>0)
h = mpf('0.5'); w = rho**h*exp(1j*pi*h)*psi1
Th = K.psiinv(w)
print("  T(0.5)=", mp.nstr(Th,8), "  (file 0.365400+0.310724i)")
print("  |psi(T(h))| - rho^h psi(1) =", mp.nstr(abs(w)-rho**h*psi1, 5),
      "   arg - pi h =", mp.nstr(mp.arg(w)-pi*h, 5))
print("  T(1)-a =", mp.nstr(K.psiinv(rho*exp(1j*pi)*psi1)-a, 5),
      "  T(2)-f(a) =", mp.nstr(K.psiinv(rho**2*exp(2j*pi)*psi1)-f(q,a,a), 5))

# --- J. Prop 6.1 left tangent values ---
hdr("J. Prop 6.1: d/dq M_q(a,b)|_{q=1} = a^b(a^b-ab)")
for (a,b) in [(mpf('0.5'),mpf('0.5')),(mpf('0.5'),mpf('1.5')),(mpf('0.8'),mpf('0.5')),
              (mpf('0.9'),mpf('2.5')),(mpf('0.3'),mpf('0.7'))]:
    formula = a**b*(a**b-a*b)
    num = diff(lambda qq: PhiInv(qq, b*Phi(qq,a)), mpf(1)-mpf('1e-12'), 1)
    print(f"  (a,b)=({a},{b}): formula={mp.nstr(formula,8)}  numeric={mp.nstr(num,8)}")

# --- K. Thm 3.1 group-5 claim: T_lin's Koenigs defect p ---
hdr("K. Thm 3.1: T_lin's Koenigs defect p is 1-periodic, p(0)=0, p(0.5) != 0")
q,a = mpf('0.5'), mpf('0.8'); K = Koenigs(q,a,N=30,tol=mpf('1e-3'))
def Tlin_up(h):
    n = int(mp.floor(h)); z = 1+(h-n)*(a-1)
    for _ in range(n): z = f(q,a,z)
    return z
psi1 = K.psi(mpf(1))
def p(h): return log(abs(K.psi(Tlin_up(h)))) - h*log(K.lm) - log(abs(psi1))
for h in [mpf('0'), mpf('0.5'), mpf('1.5'), mpf('2.5'), mpf('0.25'), mpf('3.25')]:
    print(f"  p({h}) = {mp.nstr(p(h), 12)}")
print("  T_lin stays above L? L=", mp.nstr(K.L,8), " min over [0,1] =", mp.nstr(min(Tlin_up(mpf(i)/20) for i in range(21)),8))

# --- L. Regime (C) blanket claim: "below a_-(q) there is an attracting 2-cycle" ---
hdr("L. Regime (C): is the 2-cycle attracting for ALL a < a_-(q)?")
q = mpf('0.5'); am = a_minus(q)
print("  a_-(0.5) =", mp.nstr(am, 10))
for frac in ['0.99','0.9','0.5','0.2','0.05','0.01']:
    a = am*mpf(frac)
    L = Lfix(q,a)
    # iterate f^2 from a perturbation of L to find the 2-cycle / attractor
    z = L*mpf('1.2')
    for _ in range(6000): z = f(q,a,z)
    z2 = f(q,a,z); z3 = f(q,a,z2); z4 = f(q,a,z3)
    per2 = abs(z3-z) < mpf('1e-25')
    # multiplier of the 2-cycle
    def fp(y): return Phi(q,a)/(1-q+q/f(q,a,y))
    m2 = fp(z)*fp(z2)
    print(f"  a={frac}*a_-: lam(L)={mp.nstr(lam(q,L),8):>12}  period-2 attractor? {per2}  "
          f"cycle=({mp.nstr(z,8)},{mp.nstr(z2,8)})  |mult_2|={mp.nstr(abs(m2),6)}  "
          f"p*Phi(p)-r*Phi(r)={mp.nstr(z*Phi(q,z)-z2*Phi(q,z2),4)}")

# --- M. sanity: a_- < e_q < 1 < a_+ across q ---
hdr("M. a_-(q) < e_q < 1 < a_+(q)")
for q in [mpf('0.01'),mpf('0.1'),mpf('0.5'),mpf('0.9'),mpf('0.999')]:
    print(f"  q={mp.nstr(q,5):>8}: a_-={mp.nstr(a_minus(q),8):>14} e_q={mp.nstr(e_q(q),8):>12} a_+={mp.nstr(a_plus(q),8)}  ok={a_minus(q)<e_q(q)<1<a_plus(q)}")

# --- N. Prop 2.6(3)/7.1(3): is T_q convex for a<1 on a wide range?  (file: NUMERICAL) ---
hdr("N. T_q convexity in h (file's group-6 claim), and T_lin vs T_q")
q,a = mpf('0.5'), mpf('0.8'); K = Koenigs(q,a,N=30,tol=mpf('1e-3'))
vals = [(h, diff(lambda t: K.T(t), mpf(h), 2)) for h in ['-6','-3','0','2','5','10']]
print("  T_q'' at h:", [(h, mp.nstr(v,6)) for h,v in vals])
q,a = mpf('0.5'), mpf('1.15'); K2 = Koenigs(q,a,N=30,tol=mpf('1e-3'))
vals = [(h, diff(lambda t: K2.T(t), mpf(h), 2)) for h in ['-2','0','2','5']]
print("  a=1.15 T_q'' at h:", [(h, mp.nstr(v,6)) for h,v in vals])

# --- L2. push regime (C) much further down ---
hdr("L2. Regime (C) deep: does the 2-cycle lose stability (period-doubling cascade)?")
q = mpf('0.5'); am = a_minus(q)
def fp(q,a,y): return Phi(q,a)/(1-q+q/f(q,a,y))
for expo in ['1e-3','1e-4','1e-5','1e-6','1e-8','1e-12','1e-20']:
    a = am*mpf(expo)
    z = Lfix(q,a)*mpf('1.2')
    for _ in range(20000): z = f(q,a,z)
    z2 = f(q,a,z)
    m2 = fp(q,a,z)*fp(q,a,z2)
    per2 = abs(f(q,a,z2)-z) < mpf('1e-20')
    print(f"  a={expo}*a_-  (a={mp.nstr(a,4)}): lam(L)={mp.nstr(lam(q,Lfix(q,a)),8):>12} "
          f"|mult_2|={mp.nstr(abs(m2),6):>12}  2-cycle attracting? {per2 and abs(m2)<1}")
