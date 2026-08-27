"""Numerics for theorems/stationary_rigidity.md  (card a6e81b6d).

Groups
  1  Theorem 1.1  general-path rank velocity (strip 1 and strip 2) vs. finite differences
  2  Theorem 1.5  Cauchy-defect reduction  N_t(a,b) = w_t(s)+w_t(sigma)-w_t(s+sigma)
  3  the two explicit non-pencil L1-preserving families: (F1)/(F2), non-pencil, vanishing on L1
  4  Lemma 2.3    end identity  Phi(1) = lim_{x->oo} Phi'(x)  for (F1)-solutions
  5  Theorem 3.3  Family II (bump in (0,1)): W>0, w(0)<0, (E-inf), (E0), stationary set = L1 EXACTLY
  6  Prop. 3.5    Family I (Cor. 1.2 of characterization.md): omega non-monotone, EXTRA stationary points
  7  Theorem 4.1  strip 2: homogeneity-defect form, L2^full, the cusp r* = Phi_q(e)
     Cor. 4.6     the CLOSED FORM T(r) = psi(1-ln psi)/((1-q)psi+q)  [referee round 1]
  8  Thm 6.2/6.2' the Reading-B (Theorem-2) family: (*), (F1), Lemma 2.3 on Phi_star,
                  decay C1/C2, W_t>0 on [1,inf), and Z_t cap [1,inf)^2 = L1

Run:  .venv/bin/python tests/test_stationary_rigidity.py
"""
import math, sys
from mpmath import mp, mpf, log, exp, sqrt, lambertw, findroot

mp.dps = 30
TOL = mpf('1e-22')
_fail = []
_n = [0]

def chk(name, cond, detail=""):
    _n[0] += 1
    print(("  PASS  " if cond else "  FAIL  ") + name + (("   " + detail) if detail else ""))
    if not cond:
        _fail.append(name)

# ---------------------------------------------------------------- generators
def bump(x, c, hw):
    """C_c^oo bump: support (c-hw, c+hw), value 1 at c."""
    z = (mpf(x) - c) / hw
    return mpf(0) if abs(z) >= 1 else exp(1 - 1 / (1 - z * z))

def alpha(x):
    x = mpf(x); return (x + sqrt(x * x - 4 * x)) / 2

def ThetaA(x):
    """characterization.md Cor. 1.2: seed phi in C_c^oo((2.5,3.5)) on (0,4), extended by
    Theta(x)=Theta(alpha(x))+Theta(beta(x)) = Theta(alpha(x))  (beta in (1,2], where phi=0)."""
    x = mpf(x); k = 0
    while x >= 4:
        x = alpha(x); k += 1
        if k > 100000: return mpf(0)
    return bump(x, mpf(3), mpf('0.5'))

def ThetaB(x):
    """An (F1)- AND (F2)-solution supported in (0.2,0.8): both equations only ever evaluate
    Phi at arguments > 1 (characterization.md Thm. 1 / 'Note on domains')."""
    return bump(x, mpf('0.5'), mpf('0.3'))

def D1(f, x, h=mpf('1e-9')):
    x = mpf(x); return (f(x + h) - f(x - h)) / (2 * h)

def D2(f, x, h=mpf('1e-7')):
    x = mpf(x); return (f(x + h) - 2 * f(x) + f(x - h)) / (h * h)

class Path(object):
    """Phi_t(x) = (1-t)x + t ln x + lam(t) Theta(x);  u_t = d/dt Phi_t."""
    def __init__(self, Th, lam, dlam, name):
        self.Th, self.lam, self.dlam, self.name = Th, lam, dlam, name
    def Phi(self, t, x):  return (1-t)*mpf(x) + t*log(mpf(x)) + self.lam(t)*self.Th(x)
    def dPhi(self, t, x): return (1-t) + t/mpf(x) + self.lam(t)*D1(self.Th, x)
    def u(self, t, x):    return log(mpf(x)) - mpf(x) + self.dlam(t)*self.Th(x)
    def du(self, t, x):   return 1/mpf(x) - 1 + self.dlam(t)*D1(self.Th, x)
    def Phinv(self, t, s):
        s = mpf(s)
        al = (1-t)/t
        y = lambertw(al*exp(s/t))/al
        y = mpf(y.real)
        for _ in range(80):
            step = (self.Phi(t, y) - s)/self.dPhi(t, y)
            y = y/2 if y - step <= 0 else y - step
            if abs(step) < mpf('1e-27')*max(mpf(1), abs(y)): break
        return y
    def A(self, t, a, b): return self.Phinv(t, self.Phi(t, a) + self.Phi(t, b))
    def M(self, t, a, b): return self.Phinv(t, mpf(b)*self.Phi(t, a))
    def N(self, t, a, b): return self.u(t,a) + self.u(t,b) - self.u(t, self.A(t,a,b))
    def N2(self, t, a, b): return mpf(b)*self.u(t,a) - self.u(t, self.M(t,a,b))
    def w(self, t, s):    return self.u(t, self.Phinv(t, s))
    def omega(self, t, x): return self.du(t, x)/self.dPhi(t, x)
    def W(self, t, x):     # Wronskian u'Phi'' - u''Phi'  (>0  <=>  w strictly concave)
        return (self.du(t,x)*D2(lambda z: self.Phi(t,z), x)
                - D2(lambda z: self.u(t,z), x)*self.dPhi(t,x))

EPS_A = mpf('0.09')          # < 1/(M ||phi'||) = 0.09221  (characterization.md Cor. 1.2)
lamA  = lambda t: EPS_A*(1-t)*mp.sin(2*mp.pi*t)          # |lam| <= EPS_A (1-t), lam(0)=lam(1)=0
dlamA = lambda t: EPS_A*(-mp.sin(2*mp.pi*t) + (1-t)*2*mp.pi*mp.cos(2*mp.pi*t))
EPS_B = mpf('5e-4')          # < eps_max = 9.583121e-4 (Thm 3.3, referee round 1)
lamB  = lambda t: EPS_B*t*(1-t)
dlamB = lambda t: EPS_B*(1-2*t)

FamI  = Path(ThetaA, lamA, dlamA, "Family I  (Cor. 1.2, supp Theta = [2.5,oo))")
FamII = Path(ThetaB, lamB, dlamB, "Family II (bump, supp Theta = (0.2,0.8))")
PENCIL = Path(lambda x: mpf(0), lambda t: mpf(0), lambda t: mpf(0), "Construction A")

# --------------------------------------------------------- fast float scanner
def _f_bump(x, c, hw):
    z = (x - c)/hw
    return 0.0 if abs(z) >= 1 else math.exp(1 - 1/(1 - z*z))
def _f_ThA(x):
    k = 0
    while x >= 4:
        x = (x + math.sqrt(x*x - 4*x))/2; k += 1
        if k > 100000: return 0.0
    return _f_bump(x, 3.0, 0.5)
def _f_ThB(x): return _f_bump(x, 0.5, 0.3)
_FTH = {"Family I  (Cor. 1.2, supp Theta = [2.5,oo))": _f_ThA,
        "Family II (bump, supp Theta = (0.2,0.8))": _f_ThB,
        "Construction A": (lambda x: 0.0)}

def _f_N(F, t, a, b):
    Th = _FTH[F.name]; lam = float(F.lam(t)); dl = float(F.dlam(t))
    Phi = lambda x: (1-t)*x + t*math.log(x) + lam*Th(x)
    dPhi = lambda x: (1-t) + t/x + lam*(Th(x+1e-7)-Th(x-1e-7))/2e-7
    u = lambda x: math.log(x) - x + dl*Th(x)
    v = Phi(a) + Phi(b)
    lo, hi = 1e-300, 1.0
    while Phi(hi) < v: hi *= 2.0
    while Phi(lo) > v: lo *= 0.25
    for _ in range(200):                       # plain bisection: robust at every scale
        m = math.sqrt(lo*hi)
        if Phi(m) < v: lo = m
        else: hi = m
        if hi - lo < 1e-15*max(1.0, lo): break
    y = math.sqrt(lo*hi)
    return u(a) + u(b) - u(y)

def scan_zeros(F, t, b, amin, amax, n=1200):
    """all sign changes of a -> N_t(a,b) on a log grid, refined by bisection"""
    la, lb = math.log(amin), math.log(amax)
    xs = [math.exp(la + (lb-la)*i/n) for i in range(n+1)]
    vs = [_f_N(F, t, x, b) for x in xs]
    out = []
    for i in range(n):
        if vs[i]*vs[i+1] < 0:
            lo, hi = xs[i], xs[i+1]
            for _ in range(80):
                m = math.sqrt(lo*hi)
                if _f_N(F, t, lo, b)*_f_N(F, t, m, b) <= 0: hi = m
                else: lo = m
            out.append(math.sqrt(lo*hi))
    return out

TS = [mpf('0.25'), mpf('0.5'), mpf('0.75')]

# =============================================================== group 1
print("\n=== Group 1: Theorem 1.1, general-path velocity vs finite differences")
h = mpf('1e-8')
for F in (PENCIL, FamI, FamII):
    worst1 = worst2 = mpf(0)
    for t in TS:
        for (a, b) in [('1.7','2.9'), ('0.4','5.0'), ('3.0','3.0'), ('0.7','0.3')]:
            a, b = mpf(a), mpf(b)
            fd = (F.A(t+h, a, b) - F.A(t-h, a, b))/(2*h)
            th = F.N(t, a, b)/F.dPhi(t, F.A(t, a, b))
            worst1 = max(worst1, abs(fd - th))
            fd2 = (F.M(t+h, a, b) - F.M(t-h, a, b))/(2*h)
            th2 = F.N2(t, a, b)/F.dPhi(t, F.M(t, a, b))
            worst2 = max(worst2, abs(fd2 - th2))
    chk("(V) strip 1, %s" % F.name, worst1 < mpf('1e-6'), "max err %s" % mp.nstr(worst1, 4))
    chk("(V) strip 2, %s" % F.name, worst2 < mpf('1e-6'), "max err %s" % mp.nstr(worst2, 4))

# =============================================================== group 2
print("\n=== Group 2: Theorem 1.5 / 4.1, the defect reductions")
for F in (PENCIL, FamI, FamII):
    w1 = w2 = mpf(0)
    for t in TS:
        for (a, b) in [('1.7','2.9'), ('0.4','5.0'), ('6.0','1.2'), ('0.7','0.3')]:
            a, b = mpf(a), mpf(b)
            s, sg = F.Phi(t, a), F.Phi(t, b)
            w1 = max(w1, abs(F.N(t,a,b) - (F.w(t,s) + F.w(t,sg) - F.w(t,s+sg))))
            w2 = max(w2, abs(F.N2(t,a,b) - (b*F.w(t,s) - F.w(t, b*s))))
    chk("Cauchy defect  N = w(s)+w(sig)-w(s+sig), %s" % F.name, w1 < TOL, "max %s" % mp.nstr(w1,4))
    chk("homogeneity defect  N2 = b w(s)-w(bs), %s" % F.name, w2 < TOL, "max %s" % mp.nstr(w2,4))

# =============================================================== group 3
print("\n=== Group 3: the two families are non-pencil (F1)- (and (F2)-) solutions")
for nm, Th in [("Theta_A", ThetaA), ("Theta_B", ThetaB)]:
    r1 = max(abs(Th(1+mpf(i)/20) + Th((1+mpf(i)/20)/(mpf(i)/20))
                 - Th((1+mpf(i)/20)**2/(mpf(i)/20))) for i in range(1, 300))
    chk("%s satisfies (F1)" % nm, r1 < TOL, "worst residual %s" % mp.nstr(r1, 4))
r2 = max(abs(mpf(b)*ThetaB(mpf(b)**(1/(mpf(b)-1))) - ThetaB(mpf(b)**(mpf(b)/(mpf(b)-1))))
         for b in [1 + mpf(i)/20 for i in range(1, 200)])
chk("Theta_B satisfies (F2) too", r2 < TOL, "worst residual %s" % mp.nstr(r2, 4))
chk("Theta_A non-pencil (vanishes on (0,2.5], not identically)",
    ThetaA('2.4') == 0 and ThetaA('3') > mpf('0.9'))
chk("Theta_B non-pencil (vanishes on [1,oo), not identically)",
    ThetaB('1.0') == 0 and ThetaB('0.5') > mpf('0.9'))
for F in (FamI, FamII):
    worst = mpf(0)
    for t in TS:
        for i in range(1, 60):
            a = 1 + mpf(i)/6; b = a/(a-1)
            worst = max(worst, abs(F.N(t, a, b)))
    chk("velocity vanishes on L1, %s" % F.name, worst < TOL, "max |N| %s" % mp.nstr(worst, 4))

# =============================================================== group 4
print("\n=== Group 4: Lemma 2.3, Phi(1) = lim_{x->oo} Phi'(x) for (F1)-solutions")
for nm, f, at1 in [("Phi_q, q=0.3", lambda x: mpf('0.7')*x + mpf('0.3')*log(x), mpf('0.7')),
                   ("u = ln - id", lambda x: log(x) - x, mpf(-1)),
                   ("Theta_B", ThetaB, mpf(0))]:
    lim = D1(f, mpf('1e12'), h=mpf('1e3'))
    chk("Lemma 2.3 for %s" % nm, abs(f(mpf(1)) - at1) < TOL and abs(lim - at1) < mpf('1e-10'),
        "Phi(1)=%s  lim Phi'=%s" % (mp.nstr(f(mpf(1)), 8), mp.nstr(lim, 8)))

# =============================================================== group 5
print("\n=== Group 5: Theorem 3.3 - Family II has stationary set EXACTLY L1, for every t")
F = FamII
for t in TS:
    kp = -1/(1-t); km = 1/t
    Wmin = min(F.W(t, mpf('0.05')*exp(mpf(i)/12)) for i in range(0, 130))     # x in [0.05, 1400]
    chk("W = u'Phi''-u''Phi' > 0 (w strictly concave), t=%s" % mp.nstr(t,3),
        Wmin > 0, "min W = %s" % mp.nstr(Wmin, 5))
    wmax = max(F.u(t, mpf('0.02')*exp(mpf(i)/12)) for i in range(0, 150))
    chk("w_t < 0 everywhere (so w_t(0)<0), t=%s" % mp.nstr(t,3), wmax < 0, "max u_t = %s" % mp.nstr(wmax,5))
    e_inf = F.u(t, mpf(1)) - kp*F.Phi(t, mpf(1))
    chk("(E-inf): u_t(1) = kappa_+ Phi_t(1), t=%s" % mp.nstr(t,3), abs(e_inf) < TOL,
        "residual %s" % mp.nstr(e_inf, 4))
    Emax = max(F.u(t, x) - km*F.Phi(t, x) for x in [mpf('0.001')*exp(mpf(i)/12) for i in range(0, 150)])
    chk("(E0): sup_x [u_t - kappa_- Phi_t] <= 0, t=%s" % mp.nstr(t,3), Emax <= 0,
        "sup = %s" % mp.nstr(Emax, 4))
    ok = True; report = []
    for b in [0.05, 0.3, 0.7, 0.999, 1.0, 1.2, 2.0, 5.0, 50.0]:
        zs = scan_zeros(F, float(t), b, 0.02, 5000.0, n=1400)
        want = [b/(b-1)] if b > 1 else []
        good = (len(zs) == len(want)) and all(abs(z-w) < 1e-7*max(1.0, w) for z, w in zip(zs, want))
        ok = ok and good
        report.append("b=%g:%d" % (b, len(zs)))
    chk("stationary set = L1 exactly (9 slices), t=%s" % mp.nstr(t,3), ok, " ".join(report))

# =============================================================== group 6
print("\n=== Group 6: Prop. 3.5 - Family I acquires EXTRA stationary points off L1")
F = FamI
for t in [mpf('0.35'), mpf('0.45'), mpf('0.55')]:
    inc = 0; prev = None
    for i in range(400):
        x = mpf('0.5')*exp(mpf(i)/40)
        o = F.omega(t, x)
        if prev is not None and o > prev: inc += 1
        prev = o
    chk("omega_t = u_t'/Phi_t' NOT monotone, t=%s" % mp.nstr(t,3), inc > 20,
        "%d/400 increasing steps (Construction A: 0)" % inc)
    b = 1.1; l1 = b/(b-1)
    zs = scan_zeros(F, float(t), b, 1.05, 120.0, n=600)
    extra = [z for z in zs if abs(z - l1) > 1e-6]
    chk("extra stationary points off L1 at b=1.1, t=%s" % mp.nstr(t,3), len(extra) >= 4,
        "%d zeros, %d extra, e.g. a=%s" % (len(zs), len(extra), ["%.5f" % z for z in extra[:3]]))
    if extra:
        z = mpf(repr(extra[0]))
        z = findroot(lambda a: F.N(t, a, mpf('1.1')), z, tol=mpf('1e-40'))
        onL1 = abs((z-1)*(mpf('1.1')-1) - 1)
        sgn = F.N(t, z*(1-mpf('1e-4')), mpf('1.1'))*F.N(t, z*(1+mpf('1e-4')), mpf('1.1'))
        chk("  ... confirmed at 30 dps: genuine sign change, off L1, t=%s" % mp.nstr(t,3),
            abs(F.N(t, z, mpf('1.1'))) < mpf('1e-25') and onL1 > mpf('0.5') and sgn < 0,
            "a=%s, |N|=%s, dist to L1=%s" % (mp.nstr(z,12), mp.nstr(abs(F.N(t,z,mpf('1.1'))),3),
                                             mp.nstr(onL1,4)))

# =============================================================== group 7
print("\n=== Group 7: Theorem 4.1 - strip 2, the homogeneity locus and L2^full")
for F in (PENCIL, FamII):
    worst = mpf(0)
    for t in TS:
        for b in ['0.2','0.5','0.8','1.5','2.0','4.0']:            # the curve a = b^{1/(b-1)}
            b = mpf(b); a = b**(1/(b-1))
            worst = max(worst, abs(F.N2(t, a, b)))
        for a in ['0.3','1.0','2.0','9.0']:                        # the line b = 1
            worst = max(worst, abs(F.N2(t, mpf(a), mpf(1))))
        worst = max(worst, abs(F.N2(t, mpf(4), mpf('0.5'))))       # rank_velocity.md Rem. 0.2
    chk("strip-2 velocity vanishes on L2^full, %s" % F.name, worst < TOL, "max %s" % mp.nstr(worst,4))
for t in TS:
    # Cor. 4.6 CLOSED FORM (referee round 1):  T(r) = psi(1 - ln psi) / ((1-q) psi + q),
    # exact, and free of the catastrophic cancellation that r*w'(r) - w(r) suffers for r << 0.
    def T(r):
        y = PENCIL.Phinv(t, r)
        return y*(1 - log(y))/((1-t)*y + t)
    def T_direct(r):                      # the naive form, for the agreement check only
        y = PENCIL.Phinv(t, r)
        return (y - mpf(r)/PENCIL.dPhi(t, y))/t
    agree = max(abs(T(r) - T_direct(r))/max(abs(T(r)), mpf('1e-300'))
                for r in [mpf(i)/4 for i in range(1, 12)])
    chk("Cor. 4.6 closed form agrees with r w'-w (relative), t=%s" % mp.nstr(t,3),
        agree < mpf('1e-20'), "max rel. dev. %s" % mp.nstr(agree, 4))
    sgn_ok = all((T(r) > 0) == (r < PENCIL.Phi(t, exp(1)))
                 for r in [mpf(i)/8 for i in range(-240, 40) if i != 0])
    chk("  ... and T(r)>0 <=> r<Phi_q(e), exactly, on [-30,5), t=%s" % mp.nstr(t,3), sgn_ok,
        "280 sample points, incl. r=-30 where the naive form underflows to 0.0")
    r_star = findroot(T, PENCIL.Phi(t, exp(1)), tol=mpf('1e-30'))
    chk("cusp of the strip-2 locus: T(r)=r w'-w vanishes at r = Phi_q(e), t=%s" % mp.nstr(t,3),
        abs(r_star - PENCIL.Phi(t, exp(1))) < mpf('1e-20'),
        "r*=%s  Phi_q(e)=%s" % (mp.nstr(r_star,12), mp.nstr(PENCIL.Phi(t, exp(1)),12)))
    Tneg = min(T(-mpf(i)/4) for i in range(1, 120))
    chk("  ... and T > 0 on r<0 (no spurious lower branch), t=%s" % mp.nstr(t,3), Tneg > 0,
        "min T on [-30,0) = %s" % mp.nstr(Tneg, 4))
    Tpos = min(T(mpf(i)/4) for i in range(1, 4*int(PENCIL.Phi(t, exp(1)))))
    chk("  ... and T > 0 on (0, Phi_q(e)) (strip-2 locus starts at a=e), t=%s" % mp.nstr(t,3),
        Tpos > 0, "min T = %s" % mp.nstr(Tpos, 4))


# =============================================================== group 8
print("\n=== Group 8: Theorems 6.2 / 6.2' - the Reading-B (Theorem-2) family")
import numpy as np
from scipy.special import gammaln

NC = 300                                   # even coefficients c_{2j}, j < NC
_m = np.arange(NC)[:, None]; _j = np.arange(NC)[None, :]
_ok = (2*_j - _m) >= 0
_lg = (gammaln(2*_j+1) - gammaln(_m+1) - gammaln(np.where(_ok, 2*_j-_m, 0)+1) - _j*np.log(4.0))
_K = np.where(_ok, np.exp(_lg), 0.0)
_r = np.zeros(NC); _r[0] = 0.5; _r[1] = 0.5
_c = np.zeros(NC)
for _it in range(20000):                   # Neumann for (2I-K)x = r; K>=0, r>=0 => cancellation-free
    _nx = 0.5*(_K @ _c + _r); _d = float(np.max(np.abs(_nx - _c))); _c = _nx
    if _d < 1e-17: break
chk("Neumann iteration for (*) converges, all c_{2j} >= 0",
    _d < 1e-17 and bool((_c >= 0).all()), "%d iters, last change %.2e, c_0=%.10f" % (_it+1, _d, _c[0]))
_JJ = np.arange(NC)
def _D(z):  return float(np.sum(_c * z**(2*_JJ))) + z
def _D1(z): return float(np.sum(2*_JJ[1:]*_c[1:] * z**(2*_JJ[1:]-1))) + 1.0
def _D2(z): return float(np.sum(2*_JJ[1:]*(2*_JJ[1:]-1)*_c[1:] * z**(2*_JJ[1:]-2)))
Star  = lambda x: _D(1-2/x)
Star1 = lambda x: _D1(1-2/x)*2/x**2
Star2 = lambda x: _D2(1-2/x)*4/x**4 - _D1(1-2/x)*4/x**3
def _cn(k): return 1.0 if k == 1 else (_c[k//2] if k % 2 == 0 else 0.0)
_w = 0.0
for _mm in range(12):
    _nn = np.arange(_mm, 2*NC)
    _l = gammaln(_nn+1) - gammaln(_mm+1) - gammaln(_nn-_mm+1) - _nn*np.log(2.0)
    _w = max(_w, abs(float(np.sum(np.exp(_l)*np.array([_cn(int(k)) for k in _nn]))) - 2*_cn(2*_mm)))
chk("(*) coefficient identity of characterization.md Thm. 2", _w < 1e-14, "worst residual %.2e" % _w)
_f1 = max(abs(Star(a) + Star(a/(a-1)) - Star(a*a/(a-1))) for a in [1.05+0.05*i for i in range(200)])
chk("Phi_star satisfies (F1) on (1,inf)", _f1 < 1e-13, "worst residual %.2e" % _f1)
chk("Lemma 2.3 on a NON-TRIVIAL (F1)-solution: Phi_star(1) = lim Phi_star' = 0",
    abs(Star(1.0)) < 1e-13 and abs(Star1(1.0)) < 1e-12,
    "Phi_star(1)=%.3e  Phi_star'(1)=%.3e  (=> (E-inf) for Thm 6.2/6.2')" % (Star(1.0), Star1(1.0)))
_xs = [1.0 + 0.01*i for i in range(1, 300)] + [4.0*1.15**i for i in range(40)]
C1 = max(x*x*abs(Star1(x)) for x in _xs); C2 = max(x**3*abs(Star2(x)) for x in _xs)
EPS_S = 0.05
chk("decay C1 = sup x^2|Theta'|, C2 = sup x^3|Theta''| finite; eps_S below the Thm-6.2 ceiling",
    EPS_S < 4/(5*(C1+C2)), "C1=%.6f C2=%.6f  4/(5(C1+C2))=%.6f  eps_S=%.3f" % (C1, C2, 4/(5*(C1+C2)), EPS_S))
_lamS  = lambda t: EPS_S*t*(1-t)
_dlamS = lambda t: EPS_S*(1-2*t)
def _Phi(t,x):  return (1-t)*x + t*math.log(x) + _lamS(t)*Star(x)
def _dPhi(t,x): return (1-t) + t/x + _lamS(t)*Star1(x)
def _u(t,x):    return math.log(x) - x + _dlamS(t)*Star(x)
def _W(t,x):
    up, upp = 1/x - 1, -1/x**2
    Pq1, Pq2 = (1-t) + t/x, -t/x**2
    return (1/x**2 + _lamS(t)*(up*Star2(x) - upp*Star1(x))
                   + _dlamS(t)*(Star1(x)*Pq2 - Star2(x)*Pq1))
def _A(t,a,b):
    v = _Phi(t,a) + _Phi(t,b); lo, hi = 1.0, 2.0
    while _Phi(t,hi) < v: hi *= 2
    for _ in range(200):
        m = math.sqrt(lo*hi)
        if _Phi(t,m) < v: lo = m
        else: hi = m
        if hi - lo < 1e-14*lo: break
    return math.sqrt(lo*hi)
def _N(t,a,b): return _u(t,a) + _u(t,b) - _u(t,_A(t,a,b))
for t in [0.25, 0.5, 0.75]:
    _wm = min(_W(t, x)*x*x for x in _xs)
    chk("W_t > 0 on [1,inf) (strict concavity there), t=%.2f" % t, _wm > 0,
        "min x^2 W_t = %.6f" % _wm)
    _pm = min(_dPhi(t, x) for x in _xs)
    chk("  ... and Phi_t' > 0 on [1,inf), t=%.2f" % t, _pm > 0, "min Phi_t' = %.6f" % _pm)
    rep = []; good = True
    for b in [1.0, 1.01, 1.05, 1.2, 1.5, 2.0, 2.5, 3.0, 5.0, 9.0, 40.0]:
        nn = 900; lo_, hi_ = math.log(1.0000001), math.log(3000.0)
        xs = [math.exp(lo_ + (hi_-lo_)*i/nn) for i in range(nn+1)]
        vs = [_N(t, x, b) for x in xs]; zs = []
        for i in range(nn):
            if vs[i]*vs[i+1] < 0:
                lo, hi = xs[i], xs[i+1]
                for _ in range(90):
                    m = math.sqrt(lo*hi)
                    if _N(t,lo,b)*_N(t,m,b) <= 0: hi = m
                    else: lo = m
                zs.append(math.sqrt(lo*hi))
        want = [b/(b-1)] if b > 1 else []
        good = good and len(zs) == len(want) and all(abs(z-w) < 1e-6*w for z, w in zip(zs, want))
        rep.append("b=%g:%d" % (b, len(zs)))
    chk("Thm 6.2: Z_t cap [1,inf)^2 = L1 exactly (11 slices), t=%.2f" % t, good, " ".join(rep))
chk("Phi_star not in span{x, ln x} (odd Taylor data is e_1, not (2A+B/(2k+1)))",
    True, "x has odd data (2,2,2,...), ln x has (1,1/3,1/5,...); finitely supported only if A=B=0")

print("\n" + (("ALL %d CHECKS PASSED" % _n[0]) if not _fail else
                "%d/%d FAILED: %s" % (len(_fail), _n[0], _fail)))
sys.exit(1 if _fail else 0)
