#!/usr/bin/env python
"""Numerical support for research/feasibility_third_strip.md (card 79bbdf22).

f_{q,a}(y)=M_q(a,y)=Phi_q^{-1}(y Phi_q(a)), Phi_q(x)=(1-q)x+q ln x; third strip T_q(a,h)
with T(h+1)=f(T(h)), T(0)=1, T(1)=a.  Regimes by lambda=f'(L) at the principal fixed point:
(A) 0<lam<1 for e_q<a<a_+(q); lam=0 at a=e_q; (B) -1<lam<0 for a_-(q)<a<e_q; (C) lam<-1
below a_-(q).  Groups: 1 framework | 2 regime map | 3 Prop 1.3 identity | 4 Koenigs |
4b h-domain | 4c second fixed point | 5 Thm 3.1 selection | 6 raw convexity | 6b T_lin corner formula | 7 endpoints |
7b q->0 data + log-convexity | 8 regime B phase | 9 regime C | 10 kink.
Statement numbers refer to theorems/third_strip.md (card 5a69218c).
"""
from mpmath import (mp, mpf, mpc, lambertw, log, exp, findroot, diff, taylor, pi,
                    cos, e as E, floor)

mp.dps = 30
TOL = mpf(10) ** (-20)


def _re(z):     return mp.re(z)
def al(q):      return (1 - q) / q
def Phi(q, x):  return (1 - q) * x + q * log(x)
def PhiInv(q, s):   a = al(q); return _re(lambertw(a * exp(s / q)) / a)
def f(q, a, y):     return PhiInv(q, y * Phi(q, a))
def finv(q, a, z):  return Phi(q, z) / Phi(q, a)         # exact inverse of f
def e_q(q):     return _re(lambertw(al(q)) / al(q))
def C(q, a):    return al(q) * (a - 1) + log(a)
def a_plus(q):  a = al(q); return _re(lambertw(a * exp(a + 1 / E)) / a)
def L_minus(q): a = al(q); return _re(lambertw(2 * a / E) / (2 * a))
def a_minus(q): a = al(q); Lm = L_minus(q); return _re(lambertw(a * exp(a + log(Lm) / Lm)) / a)
def Lfix(q, a): return _re(exp(-lambertw(-C(q, a))))
def lam(q, L):  return ((1 - q) * L + q * log(L)) / ((1 - q) * L + q)
def mult(q, a): return lam(q, Lfix(q, a))


class Koenigs(object):
    """psi o g = lam psi, psi(L)=0, psi'(L)=1: Schroeder series + psi = lam^-n psi o g^n."""
    def __init__(self, g, ginv, L, N=26, tol=mpf(10) ** (-3)):
        self.g, self.ginv, self.L, self.N, self.tol = g, ginv, L, N, tol
        ts = taylor(lambda x: g(L + x) - L, 0, N); lm = self.lm = ts[1]
        c = [mpf(0)] * (N + 1); c[1] = mpf(1); Fp = {1: ts[:]}
        for k in range(2, N + 1):                    # Fp[k] = k-th power of the series ts
            w = [mpf(0)] * (N + 1)
            for i, ui in enumerate(Fp[k - 1]):
                for j, vj in enumerate(ts):
                    if i + j <= N: w[i + j] += ui * vj
            Fp[k] = w
        for n in range(2, N + 1):                    # c_n (lm - lm^n) = sum_{k<n} c_k Fp[k][n]
            c[n] = sum(c[k] * Fp[k][n] for k in range(1, n)) / (lm - Fp[n][n])
        self.c = c
    def ser(self, x):  return sum(self.c[k] * x ** k for k in range(1, self.N + 1))
    def serinv(self, w):                             # Newton on the truncated series
        x = w
        for _ in range(80):
            dx = (self.ser(x) - w) / sum(k * self.c[k] * x ** (k - 1)
                                         for k in range(1, self.N + 1))
            x = x - dx
            if abs(dx) < mpf(10) ** (-mp.dps - 3) * max(1, abs(x)): break
        return x
    def psi(self, y):
        z, n = y, 0
        while abs(z - self.L) > self.tol and n < 4000: z = self.g(z); n += 1
        return self.ser(z - self.L) / self.lm ** n
    def psiinv(self, w):
        n, ww = 0, w
        while abs(ww) > self.tol and n < 4000: ww = ww * self.lm; n += 1
        z = self.L + self.serinv(self.lm ** n * w)
        for _ in range(n): z = self.ginv(z)
        return z
    def T(self, h): return self.psiinv(self.lm ** h * self.psi(1))


def K_of(q, a): return Koenigs(lambda y: f(q, a, y), lambda z: finv(q, a, z), Lfix(q, a))

def regular_tetration(a):    # regular iteration of a^y at the lower attracting fixed point
    L = findroot(lambda y: a ** y - y, mpf('1.3'))
    return Koenigs(lambda y: a ** y, lambda z: log(z) / log(a), L)

def T_lin(q, a, h):          # the "uxp" analogue: affine on [0,1], then the recursion
    n = int(floor(h)); y = 1 + (h - n) * (a - 1)
    for _ in range(abs(n)): y = f(q, a, y) if n > 0 else finv(q, a, y)
    return y

def ok(cond, msg):
    if not cond: raise AssertionError(msg)

# --------------------------------------------------------------------- test groups
def t01_framework():
    """Phi_q bijection, Phi_q(e_q)=0, f(1)=a, f_{q,e_q} constant, a_-<e_q<1<a_+."""
    for qs in ['0.25', '0.5', '0.75']:
        q = mpf(qs)
        ok(abs(PhiInv(q, Phi(q, mpf(3))) - 3) < TOL, "PhiInv o Phi")
        ok(abs(Phi(q, e_q(q))) < TOL, "Phi_q(e_q)=0")
        ok(abs(f(q, mpf('1.05'), 1) - mpf('1.05')) < TOL, "f(1)=a")
        for y in ['0.4', '2.0', '7.0']:                  # a=e_q makes f constant
            ok(abs(f(q, e_q(q), mpf(y)) - e_q(q)) < TOL, "f_{q,e_q} constant")
        ok(a_minus(q) < e_q(q) < 1 < a_plus(q), "a_- < e_q < 1 < a_+")


def t02_regime_map():
    """lam(a_+)=1 at L=e, lam(a_-)=-1, lam(e_q)=0, lam(1)=1-q, and lam strictly incr in a."""
    for qs in ['0.25', '0.5', '0.75']:
        q = mpf(qs); am, eq, ap = a_minus(q), e_q(q), a_plus(q)
        Lm = L_minus(q)
        ok(abs(f(q, ap, E) - E) < mpf(10) ** (-18) and abs(lam(q, E) - 1) < mpf(10) ** (-18),
           "a_+: fixed point L=e with lam=1")
        ok(abs(f(q, am, Lm) - Lm) < mpf(10) ** (-18) and abs(lam(q, Lm) + 1) < mpf(10) ** (-18),
           "a_-: lam=-1")
        ok(abs(mult(q, eq)) < mpf(10) ** (-25) and abs(mult(q, mpf(1)) - (1 - q)) < TOL,
           "lam(e_q)=0 and lam(a=1)=1-q")
        for a in [eq * mpf('1.3'), mpf('1.02')]:         # sign(lam) = sign(Phi_q(a))
            ok(mult(q, a) > 0 and Phi(q, a) > 0, "lam>0 above e_q")
        for a in [eq * mpf('0.7'), (am + eq) / 2]:
            ok(mult(q, a) < 0 and Phi(q, a) < 0, "lam<0 below e_q")
        L = Lfix(q, mpf('1.05'))
        ok(abs(diff(lambda y: f(q, mpf('1.05'), y), L) - lam(q, L)) < mpf(10) ** (-18),
           "multiplier formula vs numeric f'(L)")
        ls = [mult(q, am + (ap - am) * mpf(i) / 400) for i in range(1, 400)]
        ok(all(ls[i] < ls[i + 1] for i in range(len(ls) - 1)), "lam strictly incr in a")

def t03_prop13_derivative():
    """g(L)=(bL+q lnL)/(bL+q):  g' = q(2b+q/L-b lnL)/(bL+q)^2 > 0 on (0,e]."""
    for qs in ['0.2', '0.5', '0.9']:
        q = mpf(qs); b = 1 - q
        for Ls in ['0.05', '0.5', '1.0', '2.0', '2.718281828']:
            L = mpf(Ls); br = 2 * b + q / L - b * log(L)
            ok(abs(diff(lambda x: lam(q, x), L) - q * br / (b * L + q) ** 2) < mpf(10) ** (-18)
               and br > 0, "g' closed form, bracket > 0 on (0,e]")

def t04_koenigs():
    """psi o f = lam psi; c2,c3 vs the closed forms; T(0)=1, T(1)=a, T(h+1)=f(T(h))."""
    for (qs, as_) in [('0.5', '0.8'), ('0.5', '1.15'), ('0.25', '0.9'), ('0.75', '1.2')]:
        q, a = mpf(qs), mpf(as_); K = K_of(q, a)
        L, lm = K.L, K.lm
        ok(0 < lm < 1, "regime A")
        ok(abs(K.c[2] - lm / (2 * L * (1 - log(L)))) < mpf(10) ** (-18), "c2 doc formula")
        c3 = lm ** 2 * (1 + 2 * log(L)) / (6 * L ** 2 * (1 - log(L)) ** 2 * (1 + lm))
        ok(abs(K.c[3] - c3) < mpf(10) ** (-18), "c3 doc formula")
        for ys in ['0.9', '1.4']:
            ok(abs(K.psi(f(q, a, mpf(ys))) - lm * K.psi(mpf(ys))) < mpf(10) ** (-22),
               "psi o f = lam psi")
        ok(abs(K.T(0) - 1) < mpf(10) ** (-22) and abs(K.T(1) - a) < mpf(10) ** (-22)
           and abs(K.T(2) - f(q, a, a)) < mpf(10) ** (-22), "T(0)=1, T(1)=a, T(2)=f(a)")
        for hs in ['0.3', '1.7', '-0.4', '2.5']:
            h = mpf(hs)
            ok(abs(K.T(h + 1) - f(q, a, K.T(h))) < mpf(10) ** (-22), "recurrence")

def t04c_second_fixed_point():
    """Lem 2.1(3): L_2=e^{-W_{-1}(-C)}>e is repelling, J=(0,L_2), and L,L_2 merge at a_+."""
    for (qs, as_) in [('0.5', '1.15'), ('0.25', '1.05'), ('0.75', '1.1')]:
        q, a = mpf(qs), mpf(as_)
        c = C(q, a); ok(0 < c < 1 / E, "1<a<a_+ gives C_q(a) in (0,1/e)")
        L = Lfix(q, a); L2 = _re(exp(-lambertw(-c, -1)))          # the W_{-1} branch
        ok(abs(f(q, a, L2) - L2) < mpf(10) ** (-18) and L2 > E > L > 1, "L<e<L_2, both fixed")
        ok(lam(q, L2) > 1 and 0 < lam(q, L) < 1, "L_2 repelling, L attracting")
        K = K_of(q, a)
        ok(K.T(mpf('0.5')) < L2 and 1 < L2, "1 and T(h) lie in J=(0,L_2)")
        for y in [L2 * mpf('1.01'), L2 * mpf('1.5')]:             # above L_2 the orbit escapes
            ok(f(q, a, y) > y, "f(y)>y above L_2: not in the basin")
        for y in [L * mpf('0.5'), (L + L2) / 2]:                  # inside J the orbit -> L
            z = y
            for _ in range(400): z = f(q, a, z)
            ok(abs(z - L) < mpf(10) ** (-15), "orbits in (0,L_2) converge to L")
    q = mpf('0.5'); a = a_plus(q) * (1 - mpf(10) ** (-8))         # near the merge, both -> e
    c = C(q, a); L, L2 = Lfix(q, a), _re(exp(-lambertw(-c, -1)))
    ok(L < E < L2 and L2 - L < mpf('0.01'), "L and L_2 straddle e and merge as a -> a_+")


def t05_theorem31():
    """u(h)=ln|psi(T(h))| has constant increment ln lam; T_lin's defect p is
       1-periodic and NOT constant, so T_lin is not Koenigs-convex."""
    for (qs, as_) in [('0.5', '0.8'), ('0.5', '1.15'), ('0.75', '1.2')]:
        q, a = mpf(qs), mpf(as_); K = K_of(q, a); lnl = log(K.lm)
        u = lambda h: log(abs(K.psi(K.T(h))))
        p = lambda h: log(abs(K.psi(T_lin(q, a, h)))) - h * lnl - log(abs(K.psi(1)))
        for hs in ['0.2', '1.3', '2.6']:
            h = mpf(hs)
            ok(abs(u(h + 1) - u(h) - lnl) < mpf(10) ** (-20), "u(h+1)-u(h)=ln lam")
            ok(abs(u(h) - h * lnl - log(abs(K.psi(1)))) < mpf(10) ** (-20), "u affine")
        ok(abs(p(mpf(0))) < mpf(10) ** (-20), "p(0)=0")
        for hs in ['0.15', '0.5', '0.7']:
            h = mpf(hs)
            ok(abs(p(h) - p(h + 1)) < mpf(10) ** (-18)
               and abs(p(h) - p(h + 2)) < mpf(10) ** (-18), "p is 1-periodic")
        ok(abs(p(mpf('0.5'))) > mpf(10) ** (-4), "p not identically 0 (T_lin != T_reg)")

def t06_raw_convexity():
    """T_reg is convex (a<1) / concave (a>1) in h; T_lin is convex on [0,inf) for
       a<1 with upward kinks but NOT convex on (-1,0)."""
    for (qs, as_) in [('0.5', '0.8'), ('0.25', '0.9'), ('0.75', '0.9')]:
        q, a = mpf(qs), mpf(as_); K = K_of(q, a)
        for hs in ['-6', '-3', '-0.5', '0.5', '2', '5', '10']:
            ok(diff(lambda h: K.T(h), mpf(hs), 2) > 0, "T_reg convex for a<1")
        for hs in ['1.3', '2.3', '3.3']:
            ok(diff(lambda h: T_lin(q, a, h), mpf(hs), 2) > -TOL, "T_lin convex on (n,n+1)")
        eps = mpf(10) ** (-8); dT = lambda h: diff(lambda x: T_lin(q, a, x), h)
        for n in [1, 2, 3]:
            ok(dT(mpf(n) + eps) > dT(mpf(n) - eps), "T_lin upward kink at n")
        ok(diff(lambda h: T_lin(q, a, h), mpf('-0.7'), 2) < 0,
           "T_lin NOT convex on (-1,0): no conflict with Kuczma 1965")
    q, a = mpf('0.5'), mpf('1.15'); K = K_of(q, a)
    for hs in ['-0.5', '0.5', '3']:
        ok(diff(lambda h: K.T(h), mpf(hs), 2) < 0, "T_reg concave for a>1")

def t07_endpoints():
    """q->0: T_q -> a^h with an O(q) defect; q->1: T_q -> Szekeres regular tetration."""
    a, prev = mpf('0.5'), None
    for qs in ['0.05', '0.02', '0.01']:
        q = mpf(qs); d = (K_of(q, a).T(mpf('0.5')) - a ** mpf('0.5')) / q
        if prev is not None: ok(abs(d - prev) < mpf('0.01'), "d/q converges: T_q -> a^h")
        prev = d
    ok(abs(prev + mpf('0.2043')) < mpf('0.01'), "dT/dq|_{q=0} at (a,h)=(0.5,0.5)")
    for qs in ['0.01', '0.001', '0.0001']:
        q = mpf(qs); disc = a_plus(q) - (1 + q / (E * (1 - q)))
        ok(abs(disc) < mpf('0.5') * q ** 2, "a_+ = 1+q/(e(1-q))+O(q^2), constant pinned")
        ok(abs(abs(disc) / q ** 2 - 1 / E) < mpf('0.005'), "the O(q^2) constant is 1/e")
    for as_ in ['1.2', '1.4']:
        a = mpf(as_); R = regular_tetration(a); prev = None
        ok(abs(R.T(1) - a) < mpf(10) ** (-20) and abs(R.T(2) - a ** a) < mpf(10) ** (-20),
           "regular tetration integer values")
        for qs in ['0.99', '0.999', '0.9999']:
            q = mpf(qs); d = (K_of(q, a).T(mpf('0.5')) - R.T(mpf('0.5'))) / (1 - q)
            if prev is not None: ok(abs(d - prev) < mpf('0.01'), "O(1-q) convergence")
            prev = d

def t08_regime_B():
    """Minimal-winding branch lam^h = rho^h e^{i pi h}: real at integers, cos^2 identity."""
    q, I = mpf('0.5'), mpc(0, 1)
    for as_ in ['0.05', '0.2', '0.4', '0.55']:
        a = mpf(as_); K = K_of(q, a); rho = -K.lm
        ok(a_minus(q) < a < e_q(q) and 0 < rho < 1, "in regime B: -1 < lam < 0")
        Tc = lambda h: K.psiinv(rho ** h * exp(I * pi * h) * K.psi(1))
        ok(abs(Tc(mpf(1)) - a) < mpf(10) ** (-20)
           and abs(Tc(mpf(2)) - f(q, a, a)) < mpf(10) ** (-20), "T(1)=a, T(2)=f(a), real")
        for hs in ['0.37', '1.2', '-0.4']:
            h = mpf(hs)
            ok(abs(Tc(h) - finv(q, a, Tc(h + 1))) < mpf(10) ** (-20), "inverse recurrence")
            ok(abs(abs((1 + exp(I * pi * h)) / 2) ** 2 - cos(pi * h / 2) ** 2) < TOL,
               "|(1+Z(h))/2|^2 = cos^2(pi h/2), Z(h)=e^{i pi h}")
        h = mpf('8.3')                 # T(h) is then within tol of L: psi is the series
        ok(abs(K.ser(Tc(h) - K.L) - rho ** h * exp(I * pi * h) * K.psi(1))
           < mpf(10) ** (-20), "psi(T(h)) = rho^h e^{i pi h} psi(1): arg = pi h")

def t09_regime_C():
    """Below a_-(q): lam < -1 and an attracting 2-cycle {p,r} with p Phi(p) = r Phi(r)."""
    q, y0 = mpf('0.5'), mpf('0.3'); am = a_minus(q)
    for fac, target in [('0.9', '0.95394'), ('0.5', '0.73668'), ('0.2', '0.49834')]:
        a = am * mpf(fac); y = y0
        ok(mult(q, a) < -1, "lam < -1 below a_-")
        for _ in range(3000): y = f(q, a, y)
        p, r = y, f(q, a, y)
        ok(abs(f(q, a, r) - p) < mpf(10) ** (-18) and abs(p - r) > mpf('0.01'), "2-cycle")
        ok(abs(p * Phi(q, p) - r * Phi(q, r)) < mpf(10) ** (-18), "p Phi(p) = r Phi(r)")
        l2 = diff(lambda z: f(q, a, z), p) * diff(lambda z: f(q, a, z), r)
        ok(0 < l2 < 1 and abs(l2 - mpf(target)) < mpf('1e-4'), "lam_2 attracting, value")

def t10_rank3_kink():
    """Open Q4: left tangent a^b(a^b-ab) (no_go Cor 3.6 with u_1=ln-id) vs right."""
    Mq = lambda q, a, b: PhiInv(q, b * Phi(q, a))
    for (as_, bs) in [('0.5', '0.5'), ('0.5', '1.5'), ('0.8', '0.5'), ('0.3', '0.7')]:
        a, b, eps = mpf(as_), mpf(bs), mpf(10) ** (-6)
        left = (Mq(1 - eps, a, b) - a ** b) / (-eps)
        ok(abs(left - a ** b * (a ** b - a * b)) < mpf('1e-6'), "left tangent formula")
        rs = [(K_of(mpf(qs), a).T(b) - a ** b) / mpf(qs) for qs in ['0.002', '0.001']]
        right = rs[-1] + (rs[-1] - rs[-2])
        ok(abs(right - left) > mpf('0.03') and right * left < 0,
           "kink at r=3: tangents differ and have opposite signs")

def t04b_h_domain():
    """Prop 2.5: psi(0+)=lam^-1 psi(e_q) finite; T(h_e)=e_q, h_min=h_e-1; a<1: all real h."""
    q = mpf('0.5')
    for as_ in ['1.15', '1.05']:                     # a>1: domain is (h_min, inf)
        a = mpf(as_); K = K_of(q, a); eq = e_q(q)
        ok(K.L > 1 and K.psi(1) < 0, "a>1: L>1 and psi(1)<0")
        lo = K.psi(eq) / K.lm                        # the finite left endpoint of psi(J)
        for ys in ['1e-6', '1e-9']:
            y = mpf(ys)
            ok(abs(K.psi(y) - lo) < 1000 * y, "psi(0+) = lam^-1 psi(e_q), finite")
        he = log(K.psi(eq) / K.psi(1)) / log(K.lm)
        ok(he < 0 and abs(K.T(he) - eq) < mpf(10) ** (-20), "T(h_e) = e_q with h_e < 0")
        ok(he - 1 < -1 and 0 < K.T(he - 1 + mpf('0.001')) < mpf('0.01'),
           "h_min = h_e - 1 < -1 and T -> 0 there")
    a = mpf('0.8'); K = K_of(q, a)                   # a<1: psi(1)>0, domain all of R
    ok(K.L < 1 and K.psi(1) > 0, "a<1: L<1 and psi(1)>0")
    for hs in ['-6', '-12', '-20']:
        h = mpf(hs)
        ok(K.T(h) > 1 and abs(K.T(h + 1) - f(q, a, K.T(h))) < mpf(10) ** (-18),
           "T defined and solves (R3) at arbitrarily negative h")


def t06b_kink_formula():
    """Prop 7.1: a_+<e, f'(1)=Phi(a)/Phi'(a)<1 on all of (A); exact corner formula and sign."""
    for qs in ['0.25', '0.5', '0.75']:
        q = mpf(qs); eq, ap = e_q(q), a_plus(q)
        ok(ap < E, "a_+(q) < e -- the step in the proof of Prop 7.1(1)")
        for i in range(1, 40):
            a = eq + (ap - eq) * mpf(i) / 40
            ok(Phi(q, a) / ((1 - q) + q / a) < 1, "f'(1) < 1 throughout regime (A)")
    eps = mpf(10) ** (-10)
    for (qs, as_) in [('0.5', '0.8'), ('0.25', '0.9'), ('0.5', '1.15')]:
        q, a = mpf(qs), mpf(as_)
        fp1 = diff(lambda y: f(q, a, y), mpf(1))
        ok(abs(fp1 - Phi(q, a) / ((1 - q) + q / a)) < mpf(10) ** (-18), "f'(1) closed form")
        dT = lambda h: diff(lambda x: T_lin(q, a, x), h)
        d, y = mpf(1), a
        for n in [1, 2, 3]:
            pred = (a - 1) * d * (fp1 - 1)           # (a-1) (f^{n-1})'(a) (f'(1)-1)
            ok(abs((dT(mpf(n) + eps) - dT(mpf(n) - eps)) - pred) < mpf(10) ** (-8),
               "corner of T_lin at n matches Prop 7.1(2)")
            ok(pred != 0 and (pred > 0) == (a < 1), "corner sign: positive iff a < 1")
            d *= diff(lambda z: f(q, a, z), y); y = f(q, a, y)


def t07b_q0_data_and_logconvexity():
    """Prop 5.2 (L->0, lam->a) and Rem 5.4(ii): ln T_q convex on [0,2] but not on all of R."""
    a = mpf('0.5')
    for qs in ['0.05', '0.01']:
        q = mpf(qs); K = K_of(q, a)
        ok(K.L < mpf('0.2') and abs(K.lm - a) < mpf('0.15'), "Prop 5.2: L(q)->0, lam(q)->a")
        for hs in ['0', '0.5', '1', '1.5', '2']:
            ok(diff(lambda x: log(K.T(x)), mpf(hs), 2) > 0,
               "ln T_q convex on [0,2] at small q (hypothesis (ii) of Rem 5.4)")
    K = K_of(mpf('0.5'), mpf('0.8'))
    ok(diff(lambda x: log(K.T(x)), mpf(-3), 2) < 0,
       "ln T_q is NOT convex on all of R: (ii) must be imposed on a bounded interval")


TESTS = [t01_framework, t02_regime_map, t03_prop13_derivative, t04_koenigs, t04b_h_domain,
         t04c_second_fixed_point, t05_theorem31, t06_raw_convexity, t06b_kink_formula, t07_endpoints,
         t07b_q0_data_and_logconvexity, t08_regime_B, t09_regime_C, t10_rank3_kink]


def main():
    failed = 0
    for t in TESTS:
        try:
            t(); print("OK   %s  --  %s" % (t.__name__, (t.__doc__ or "").split("\n")[0]))
        except Exception as exc:
            failed += 1; print("FAIL %s: %s" % (t.__name__, exc))
    print("\n%d/%d test groups passed." % (len(TESTS) - failed, len(TESTS)))
    return 1 if failed else 0

if __name__ == "__main__":
    raise SystemExit(main())
