#!/usr/bin/env python
"""Numerical support for theorems/pencil.md (card 67506f2a).

Pencils Phi_t = (1-t)Phi_0 + t Phi_1 of generators on X=(0,inf); A_t(a,b)=Phi_t^-1(Phi_t a+Phi_t b),
M_t(a,b)=Phi_t^-1(b Phi_t a); u = Phi_1 - Phi_0 (t-independent).

Pencils used:  A  = (id, ln)              Construction A, Agr(A)=L1, Agr(M)=L2_full
               P2 = (-1/x, ln x)          Agr(A)={a+b=1}, Agr(M)={b=1} u {a=b^(1/(1-b))}
               S  = (id, ln x + eps sin(w ln x)),  w = pi/ln2, eps = 0.9/w   [non-concave]

Groups: 1 base-locus lemma (Lem 1.1/1.2) on Construction A | 2 pencil velocity (Thm 2.1) vs central
differences | 3 two-defect identity (Thm 2.5) | 4 pencil P2: Lambert inverse, Agr(A), Agr(M),
exactness scan (Thm 3.1/3.2) | 5 P2 both strips (Thm 5.3), end conditions (Def 4.5, Lem 4.7) |
6 sharpness pencil S: non-concavity, three agreement curves, exactness survives (Sec 6.3) |
7 exactness scan for Construction A + no-wobble (Cor 3.4) | 8 Cor 4.8 / Lemma 4.7 end identities |
9 inversion covariance (Lem 6.2): full inversion on strip 1, HALF inversion on strip 2 [referee round 1].
Statement numbers refer to theorems/pencil.md.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mpmath import mp, mpf, lambertw, log, exp, sin, cos, pi, sqrt

mp.dps = 30
TS = [mpf(0), mpf('0.25'), mpf('0.5'), mpf('0.75'), mpf(1)]      # >= 3 interior values
TI = [mpf('0.25'), mpf('0.5'), mpf('0.75')]

def ok(c, m):
    if not c: raise AssertionError(m)

def bisect(f, lo, hi, n=250):
    flo = f(lo) > 0
    for _ in range(n):
        mid = (lo + hi) / 2
        if (f(mid) > 0) == flo: lo = mid
        else: hi = mid
    return (lo + hi) / 2

class Pencil(object):
    """A pencil of generators, with a generic bracketed inverse and an optional closed form."""
    def __init__(self, name, P0, P1, dP0, dP1, inv=None):
        self.name, self.P0, self.P1, self._inv = name, P0, P1, inv
        self.dP0, self.dP1 = dP0, dP1
    def Phi(self, t, x):  return (1 - t) * self.P0(x) + t * self.P1(x)
    def u(self, x):       return self.P1(x) - self.P0(x)
    def up(self, x):      return self.dP1(x) - self.dP0(x)
    def Phip(self, t, x): return (1 - t) * self.dP0(x) + t * self.dP1(x)
    def omega(self, t, x): return self.up(x) / self.Phip(t, x)
    def inv(self, t, s):
        if self._inv is not None:
            v = self._inv(t, s)
            if v is not None: return v
        lo, hi = mpf('1e-25'), mpf('1e12')
        while self.Phi(t, hi) < s: hi *= 4
        while self.Phi(t, lo) > s: lo /= 4
        return bisect(lambda x: self.Phi(t, x) - s, lo, hi, 400)
    def A(self, t, a, b): return self.inv(t, self.Phi(t, a) + self.Phi(t, b))
    def M(self, t, a, b): return self.inv(t, b * self.Phi(t, a))
    def vA(self, t, a, b):
        y = self.A(t, a, b); return (self.u(a) + self.u(b) - self.u(y)) / self.Phip(t, y)
    def vM(self, t, a, b):
        z = self.M(t, a, b); return (b * self.u(a) - self.u(z)) / self.Phip(t, z)

# --- Construction A -------------------------------------------------------------------
def _invA(t, s):
    if t == 0: return s
    if t == 1: return exp(s)
    a = (1 - t) / t
    return mp.re(lambertw(a * exp(s / t)) / a)
CA = Pencil('CA (id, ln)', lambda x: x, lambda x: log(x),
            lambda x: mpf(1), lambda x: 1 / x, _invA)

# --- pencil 2: (-1/x, ln x) ------------------------------------------------------------
def _invP2(t, s):
    if t == 0: return -1 / s
    if t == 1: return exp(s)
    y = mp.re(lambertw((1 - t) / t * exp(-s / t)))
    return (1 - t) / (t * y)
P2 = Pencil('P2 (-1/x, ln)', lambda x: -1 / x, lambda x: log(x),
            lambda x: 1 / x**2, lambda x: 1 / x, _invP2)

# --- sharpness pencil S ---------------------------------------------------------------
WS = pi / log(2)
EPS = mpf('0.9') / WS
def G(x):    return log(x) + EPS * sin(WS * log(x))
def Gpp(x):
    v = log(x); return -(1 + EPS * WS * cos(WS * v) + EPS * WS**2 * sin(WS * v)) / x**2
def Gp(x):   return (1 + EPS * WS * cos(WS * log(x))) / x
SH = Pencil('S (id, ln+eps sin)', lambda x: x, G, lambda x: mpf(1), Gp)

# L1, L2_full parametrisations (DEFINITIONS.md 3.2)
def L1(a):  return a / (a - 1)                       # a>1
def L2(b):  return b ** (1 / (b - 1))                # b>0, b!=1

# ======================================================================================
def t01_base_locus_construction_A():
    """Lemma 1.1/1.2 + Rem 3.6: on L1 and L2_full the value is t-independent and the velocity is 0."""
    worst = mpf(0)
    for a in [mpf('1.2'), mpf('1.5'), mpf(2), mpf(3), mpf(7)]:
        b = L1(a); c = a * b
        for t in TS:
            worst = max(worst, abs(CA.A(t, a, b) - c))
            ok(abs(CA.A(t, a, b) - c) < mpf('1e-25'), 'A_t off L1 value at a=%s t=%s' % (a, t))
        for t in TI:
            ok(abs(CA.vA(t, a, b)) < mpf('1e-25'), 'dA/dt != 0 on L1 at a=%s' % a)
    for b in [mpf('0.2'), mpf('0.5'), mpf(1), mpf(2), mpf(5)]:
        a = mpf(3) if b == 1 else L2(b); c = a * b
        for t in TS:
            worst = max(worst, abs(CA.M(t, a, b) - c))
            ok(abs(CA.M(t, a, b) - c) < mpf('1e-25'), 'M_t off L2 value at b=%s t=%s' % (b, t))
        for t in TI:
            ok(abs(CA.vM(t, a, b)) < mpf('1e-25'), 'dM/dt != 0 on L2 at b=%s' % b)
    ok(abs(CA.A(mpf('0.5'), mpf(2), mpf(2)) - 4) < mpf('1e-25'), '2[1+q]2 != 4')
    ok(abs(CA.M(mpf('0.5'), mpf(2), mpf(2)) - 4) < mpf('1e-25'), '2[2+q]2 != 4')
    return 'group 1  base-locus lemma on Construction A (L1, L2_full, 5 t each): worst |A_t-c| = %s' % mp.nstr(worst, 3)

def t02_velocity_vs_central_difference():
    """Theorem 2.1 (V): analytic velocity == central difference in t, both strips, all pencils."""
    worst = mpf(0); h = mpf('1e-10')
    pts = [(mpf('1.7'), mpf('2.3')), (mpf('0.4'), mpf(5)), (mpf('0.9'), mpf('0.9')), (mpf(3), mpf('0.6'))]
    for P in (CA, P2, SH):
        for t in TI:
            for (a, b) in pts:
                fd = (P.A(t + h, a, b) - P.A(t - h, a, b)) / (2 * h)
                rel = abs(fd - P.vA(t, a, b)) / max(mpf(1), abs(fd))
                worst = max(worst, rel)
                ok(rel < mpf('1e-15'), 'A velocity mismatch %s t=%s (a,b)=(%s,%s)' % (P.name, t, a, b))
                fd = (P.M(t + h, a, b) - P.M(t - h, a, b)) / (2 * h)
                rel = abs(fd - P.vM(t, a, b)) / max(mpf(1), abs(fd))
                worst = max(worst, rel)
                ok(rel < mpf('1e-15'), 'M velocity mismatch %s t=%s' % (P.name, t))
    return 'group 2  velocity formula (V) vs central differences, 3 pencils x 3 t x 4 pts x 2 strips: worst rel err = %s' % mp.nstr(worst, 3)

def t03_two_defect_identity():
    """Theorem 2.5: (1-t)D0 + tD1 = 0 and N_t = D1/(1-t) = -D0/t, both strips."""
    worst = mpf(0)
    pts = [(mpf('1.7'), mpf('2.3')), (mpf('0.4'), mpf(5)), (mpf('0.9'), mpf('0.9')), (mpf(3), mpf('0.6'))]
    for P in (CA, P2, SH):
        for t in TI:
            for (a, b) in pts:
                y = P.A(t, a, b)
                D0 = P.P0(a) + P.P0(b) - P.P0(y); D1 = P.P1(a) + P.P1(b) - P.P1(y)
                N = P.u(a) + P.u(b) - P.u(y)
                sc = max(mpf(1), abs(N))
                worst = max(worst, abs((1 - t) * D0 + t * D1) / sc, abs(N - D1 / (1 - t)) / sc,
                            abs(N + D0 / t) / sc)
                ok(abs((1 - t) * D0 + t * D1) < mpf('1e-22') * sc, 'defining identity %s' % P.name)
                ok(abs(N - D1 / (1 - t)) < mpf('1e-22') * sc, 'N != D1/(1-t) %s' % P.name)
                ok(abs(N + D0 / t) < mpf('1e-22') * sc, 'N != -D0/t %s' % P.name)
                z = P.M(t, a, b)
                E0 = b * P.P0(a) - P.P0(z); E1 = b * P.P1(a) - P.P1(z)
                N2 = b * P.u(a) - P.u(z); sc = max(mpf(1), abs(N2))
                ok(abs((1 - t) * E0 + t * E1) < mpf('1e-22') * sc, 'strip-2 defining identity %s' % P.name)
                ok(abs(N2 - E1 / (1 - t)) < mpf('1e-22') * sc, 'strip-2 N != D1/(1-t) %s' % P.name)
    return 'group 3  two-defect identity (2.1)-(2.3), 3 pencils x 3 t x 4 pts x 2 strips: worst = %s' % mp.nstr(worst, 3)

def t04_pencil2_agreement_sets():
    """Sec 6.2: Lambert inverse; Agr(A)={a+b=1}; Agr(M)={b=1} u {a=b^(1/(1-b))}; Thm 3.1/3.2."""
    worst = mpf(0)
    for t in TI:
        for s in [mpf(-8), mpf(-3), mpf('-0.5'), mpf(2), mpf(6)]:
            x = _invP2(t, s); worst = max(worst, abs(P2.Phi(t, x) - s))
            ok(abs(P2.Phi(t, x) - s) < mpf('1e-25'), 'Lambert inverse wrong t=%s s=%s' % (t, s))
    for a in [mpf('0.1'), mpf('0.2'), mpf('0.5'), mpf('0.75'), mpf('0.9')]:
        b = 1 - a; c = a * b
        for t in TS:
            ok(abs(P2.A(t, a, b) - c) < mpf('1e-25'), 'A_t not constant on {a+b=1} a=%s t=%s' % (a, t))
        for t in TI:
            ok(abs(P2.vA(t, a, b)) < mpf('1e-25'), 'dA/dt != 0 on {a+b=1} a=%s' % a)
    for b in [mpf('0.25'), mpf('0.5'), mpf(1), mpf(2), mpf(3)]:
        a = mpf('1.7') if b == 1 else b ** (1 / (1 - b))
        c = a / b
        for t in TS:
            ok(abs(P2.M(t, a, b) - c) < mpf('1e-24'), 'M_t not constant on Agr(M) b=%s t=%s' % (b, t))
        for t in TI:
            ok(abs(P2.vM(t, a, b)) < mpf('1e-24'), 'dM/dt != 0 on Agr(M) b=%s' % b)
    return 'group 4  pencil P2: Lambert inverse (worst %s), Agr(A)={a+b=1} and Agr(M) constant in t, velocities 0' % mp.nstr(worst, 3)

def t05_pencil2_both_strips_and_end_conditions():
    """Thm 5.3 for P2 (unique both-strips point, root of a+a^a=1) and Def 4.5 / Lem 4.7."""
    phi = lambda a: a * log(a) - log(1 - a)
    astar = bisect(phi, mpf('0.05'), mpf('0.9'), 400)
    bstar = 1 - astar
    ok(abs(astar + astar ** astar - 1) < mpf('1e-25'), 'a* does not solve a+a^a=1')
    ok(abs(bstar - astar ** astar) < mpf('1e-25'), 'b* != (a*)^(a*)')
    for t in TS:
        ok(abs(P2.A(t, astar, bstar) - astar * bstar) < mpf('1e-24'), 'A_t moves at (a*,b*)')
        ok(abs(P2.M(t, astar, bstar) - astar / bstar) < mpf('1e-24'), 'M_t moves at (a*,b*)')
    for t in TI:
        ok(abs(P2.vA(t, astar, bstar)) < mpf('1e-24'), 'strip-1 velocity != 0 at (a*,b*)')
        ok(abs(P2.vM(t, astar, bstar)) < mpf('1e-24'), 'strip-2 velocity != 0 at (a*,b*)')
    # uniqueness of the both-strips point on {a+b=1}: phi has one sign change on (0,1)
    signs = [phi(mpf(k) / 200) > 0 for k in range(1, 200)]
    ok(sum(1 for i in range(len(signs) - 1) if signs[i] != signs[i + 1]) == 1,
       'a+a^a=1 has more than one root on (0,1)')
    # end conditions (Sec 6.2): Ehat_+(sigma) = -1/(t x)  and  Ehat_-(sigma) = -ln x/(1-t)
    worst = mpf(0)
    for t in TI:
        kp, km = 1 / t, -1 / (1 - t)
        ok(abs(P2.omega(t, mpf('1e12')) - kp) < mpf('1e-10'), 'kappa_+ != 1/t')
        ok(abs(P2.omega(t, mpf('1e-12')) - km) < mpf('1e-10'), 'kappa_- != -1/(1-t)')
        for x in [mpf('0.3'), mpf(1), mpf(4)]:
            Ep = -P2.u(x) + kp * P2.Phi(t, x); Em = -P2.u(x) + km * P2.Phi(t, x)
            worst = max(worst, abs(Ep + 1 / (t * x)), abs(Em + log(x) / (1 - t)))
            ok(abs(Ep + 1 / (t * x)) < mpf('1e-25'), 'Ehat_+ != -1/(tx)')
            ok(abs(Em + log(x) / (1 - t)) < mpf('1e-25'), 'Ehat_- != -ln x/(1-t)')
            ok(Ep < 0, 'Ehat_+ >= 0: a sigma>0 branch would exist')
        # Lemma 4.7 at beta = 0+, a_0 = 1:  u(1) = kappa_- Phi_t(1)
        ok(abs(P2.u(1) - km * P2.Phi(t, mpf(1))) < mpf('1e-25'), 'end identity fails for P2')
    return ('group 5  P2 both strips: a* = %s, b* = %s, A=%s, M=%s (t-independent); '
            'Ehat_+ = -1/(tx) < 0 and Ehat_- = -ln x/(1-t) (worst %s), Lemma 4.7 verified'
            % (mp.nstr(astar, 20), mp.nstr(bstar, 20), mp.nstr(astar * bstar, 12),
               mp.nstr(astar / bstar, 12), mp.nstr(worst, 3)))

def t06_sharpness_non_concave_pencil():
    """Sec 6.3: S violates strict concavity; Agr(A) has three curves; Thm 3.1 still holds."""
    ok(1 - EPS * WS > 0, 'G not increasing')
    signs = [Gpp(mpf(x)) > 0 for x in ['0.3', '0.6', '1', '3', '5']]
    ok(len(set(signs)) == 2, 'Wronskian G" does not change sign')
    # closed form for the diagonal agreement points: theta = 2.7 sin(theta), a = 2^(1 +- theta/pi)
    th = bisect(lambda th: th - mpf('2.7') * sin(th), mpf('1.5'), mpf(3), 400)
    diag = [2 ** (1 - th / pi), mpf(2), 2 ** (1 + th / pi)]
    rho = lambda v: 2 * G(exp(v)) - G(2 * exp(v))
    for a in diag:
        ok(abs(rho(log(a))) < mpf('1e-25'), 'closed-form diagonal root fails at a=%s' % mp.nstr(a, 12))
        ok(abs(SH.A(mpf(0), a, a) - SH.A(mpf(1), a, a)) < mpf('1e-22'), 'A_0 != A_1 at a=%s' % a)
        for t in TS:
            ok(abs(SH.A(t, a, a) - 2 * a) < mpf('1e-22'), 'A_t != 2a at diagonal agreement point')
        for t in TI:
            ok(abs(SH.vA(t, a, a)) < mpf('1e-22'), 'velocity != 0 at diagonal agreement point')
    for a in [mpf('1.1'), mpf('1.5'), mpf('2.5'), mpf(4)]:
        for t in TI:
            ok(abs(SH.vA(t, a, a)) > mpf('0.01'), 'velocity vanishes off Agr(A) at a=%s' % a)
    # the slice b=2 of Agr(A) has three points -> Thm 4.4(1) fails without concavity
    def slice_roots(b, amax=mpf(30), n=3000):
        f = lambda a: G(a) + G(b) - G(a + b); out = []; prev = None
        for k in range(1, n + 1):
            a = amax * k / n; val = f(a)
            if prev is not None and (val > 0) != (prev[1] > 0): out.append(bisect(f, prev[0], a, 300))
            prev = (a, val)
        return out
    r2 = slice_roots(mpf(2))
    ok(len(r2) == 3, 'slice b=2 has %d roots, expected 3' % len(r2))
    for a in r2:
        for t in TI:
            ok(abs(SH.vA(t, a, mpf(2))) < mpf('1e-20'), 'velocity != 0 on slice root a=%s' % a)
    return ('group 6  sharpness pencil S: G" changes sign (no concavity, Prop 4.1); theta* = %s; '
            'diagonal Agr(A) = {%s, 2, %s}; slice b=2 has 3 roots {%s}; all stationary for every t, '
            'nearby points not' % (mp.nstr(th, 12), mp.nstr(diag[0], 12), mp.nstr(diag[2], 12),
                                   ', '.join(mp.nstr(r, 12) for r in r2)))

def t07_exactness_scan_and_no_wobble():
    """Thm 3.1 (scan: velocity vanishes only on Agr(A)) and Cor 3.4 (strict monotonicity in t)."""
    n = 0
    for t in TI:
        for i in range(1, 26):
            for j in range(1, 26):
                a = mpf(i) / 4; b = mpf(j) / 4
                d = a + b - a * b                      # 0 exactly on L1
                if abs(d) < mpf('0.02'): continue
                v = CA.vA(t, a, b); n += 1
                ok(v != 0 and (v > 0) == (d < 0), 'CA: sign/zero wrong at (%s,%s) t=%s' % (a, b, t))
                s = a + b - 1                          # P2: sign(A_1 - A_0) = sign(a+b-1)
                if abs(s) > mpf('0.02'):
                    v2 = P2.vA(t, a, b)
                    ok(v2 != 0 and (v2 > 0) == (s > 0), 'P2: sign/zero wrong at (%s,%s)' % (a, b))
    # Cor 3.4: t -> A_t(a,b) strictly monotone off Agr(A)
    for P, pts in ((CA, [(mpf('1.3'), mpf(4)), (mpf('0.5'), mpf('0.5'))]),
                   (P2, [(mpf('1.3'), mpf(4)), (mpf('0.2'), mpf('0.3'))])):
        for (a, b) in pts:
            vals = [P.A(mpf(k) / 20, a, b) for k in range(21)]
            inc = [vals[k + 1] > vals[k] for k in range(20)]
            ok(len(set(inc)) == 1, 'wobble detected for %s at (%s,%s)' % (P.name, a, b))
    return 'group 7  exactness scan: %d off-locus grid points, velocity nonzero with the sign of A_1-A_0 (CA and P2, 3 t); no wobble on 4 sample fibres' % n

def t08_wronskian_and_end_identities():
    """Prop 4.1 (W_t is t-independent), Cor 4.8 (Construction A in four lines), Lem 4.7."""
    worst = mpf(0)
    for P, W in ((CA, lambda x: -1 / x**2), (P2, lambda x: 1 / x**4), (SH, Gpp)):
        for x in [mpf('0.4'), mpf(1), mpf('2.5'), mpf(6)]:
            for t in TS:
                # W_t = u' Phi_t'' - u'' Phi_t'  computed by differences of the analytic Phip
                h = mpf('1e-8')
                Ptp = lambda y: P.Phip(t, y)
                upp = (P.up(x + h) - P.up(x - h)) / (2 * h)
                Ppp = (Ptp(x + h) - Ptp(x - h)) / (2 * h)
                Wt = P.up(x) * Ppp - upp * Ptp(x)
                worst = max(worst, abs(Wt + W(x)) / max(mpf(1), abs(W(x))))
                ok(abs(Wt + W(x)) < mpf('1e-6') * max(mpf(1), abs(W(x))),
                   'W_t != -W at %s x=%s t=%s' % (P.name, x, t))
    # Cor 4.8 for Construction A at t=0: E_+(sigma) = ln sigma, sigma* = 1
    for s in [mpf('0.3'), mpf(1), mpf(3)]:
        Ep = CA.u(s) - (-1) * CA.Phi(mpf(0), s)      # w_0 = u, kappa_+ = -1
        ok(abs(Ep - log(s)) < mpf('1e-25'), 'E_+(sigma) != ln sigma')
    # Lemma 4.7 for Construction A: beta = +inf, a_0 = 1, kappa_+ = -1/(1-q)
    for t in TI:
        kp = -1 / (1 - t)
        ok(abs(CA.omega(t, mpf('1e12')) - kp) < mpf('1e-10'), 'kappa_+ wrong for CA')
        ok(abs(CA.u(1) - kp * CA.Phi(t, mpf(1))) < mpf('1e-25'), 'end identity fails for CA')
    return 'group 8  Prop 4.1: W_t = -W (Phi_0,Phi_1) for 3 pencils x 4 x x 5 t, worst rel %s; Cor 4.8 E_+(s)=ln s; Lemma 4.7 verified for CA and P2' % mp.nstr(worst, 3)

def t09_inversion_covariance():
    """Lemma 6.2 (referee round 1): Phi = -Psi(1/x) => A_Phi(a,b)=1/A_Psi(1/a,1/b) and
    M_Phi(a,b)=1/M_Psi(1/a,b) -- the scalar slot rides through, so strip 2 uses the HALF inversion."""
    worst = mpf(0)
    for t in TS:
        for x in [mpf('0.4'), mpf(1), mpf('2.5'), mpf(9)]:
            ok(abs(P2.Phi(t, x) + CA.Phi(t, 1 / x)) < mpf('1e-25'), 'Phi_t != -Phi^A_t(1/x)')
    for t in [mpf('0.42')] + TI:
        for (a, b) in [(mpf('1.9'), mpf('2.6')), (mpf('0.7'), mpf('0.3')), (mpf(4), mpf('1.5'))]:
            dA = abs(P2.A(t, a, b) - 1 / CA.A(t, 1 / a, 1 / b))
            dM = abs(P2.M(t, a, b) - 1 / CA.M(t, 1 / a, b))
            worst = max(worst, dA, dM)
            ok(dA < mpf('1e-24'), 'strip-1 full-inversion covariance fails t=%s' % t)
            ok(dM < mpf('1e-24'), 'strip-2 half-inversion covariance fails t=%s' % t)
    ref = P2.M(mpf('0.42'), mpf('1.9'), mpf('2.6'))            # referee value, 20 dps
    ok(abs(ref - mpf('1.7584369090977753119')) < mpf('1e-19'), 'referee M value not reproduced')
    # Agr(M) of P2 = half-inversion image of L2_full:  b^(1/(1-b)) = 1 / b^(1/(b-1))
    for b in [mpf('0.5'), mpf(2), mpf(3), mpf('0.2')]:
        ok(abs(b ** (1 / (1 - b)) - 1 / L2(b)) < mpf('1e-25'), 'half-inversion image of L2 wrong')
    # the two charts DIFFER: (2,2) -> (1/2,1/2) under full, (1/2,2) under half
    h = mpf('0.5')
    ok(abs(P2.M(mpf('0.5'), h, mpf(2)) - P2.M(mpf('0.9'), h, mpf(2))) < mpf('1e-24'),
       '(1/2,2) should lie in Agr(M)')
    ok(abs(h + 2 - 1) > mpf('1'), '(1/2,2) should NOT lie in Agr(A)')
    ok(abs(P2.M(mpf('0.3'), h, h) - P2.M(mpf('0.8'), h, h)) > mpf('0.1'),
       '(1/2,1/2) should NOT lie in Agr(M)')
    ok(abs(P2.A(mpf('0.3'), h, h) - P2.A(mpf('0.8'), h, h)) < mpf('1e-24'),
       '(1/2,1/2) should lie in Agr(A)')
    return ('group 9  inversion covariance (Lem 6.2): A by the full inversion, M by the HALF '
            'inversion, worst %s; M_P2(0.42;1.9,2.6) = %s = 1/M_CA(0.42;1/1.9,2.6); Agr(M) is the '
            'half-inversion image of L2_full; (1/2,2) in Agr(M) but not Agr(A), (1/2,1/2) vice versa'
            % (mp.nstr(worst, 3), mp.nstr(ref, 20)))

GROUPS = [t01_base_locus_construction_A, t02_velocity_vs_central_difference,
          t03_two_defect_identity, t04_pencil2_agreement_sets,
          t05_pencil2_both_strips_and_end_conditions, t06_sharpness_non_concave_pencil,
          t07_exactness_scan_and_no_wobble, t08_wronskian_and_end_identities,
          t09_inversion_covariance]

def main():
    only = sys.argv[1:]
    fails = []
    for g in GROUPS:
        if only and not any(o in g.__name__ for o in only): continue
        try:
            print('PASS  %s' % g())
        except Exception as exc:
            fails.append((g.__name__, exc)); print('FAIL  %s: %s' % (g.__name__, exc))
    print('\n%d/%d groups passed (theorems/pencil.md, card 67506f2a)'
          % (len(GROUPS) - len(fails), len(GROUPS)))
    return 1 if fails else 0

if __name__ == '__main__':
    sys.exit(main())
