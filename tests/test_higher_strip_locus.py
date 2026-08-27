"""tests/test_higher_strip_locus.py -- companion to theorems/higher_strip_locus.md.

Groups
  1  window geometry: the admissible q-interval of the third strip at fixed a,
     and which classical endpoint it actually reaches           (Thm A.1)
  2  the key lemma: Upsilon(z) = V_{q,a}(z)/z is strictly decreasing on (0,L)
     for 1<a<a_+(q); and the one-sided crossing for e_q<a<1     (Lem A.4/A.5)
  3  the sandwich half of the k=3 sign law: sign(T_q(a,h) - a^h) (Thm A.6)
  4  L_3 in regime (A), and the derivative half at integer heights (Thm A.8)
  5  the derivative half at real heights + the exact reduction  ([NUMERICAL])
  6  Part B: the fourth strip, L_4, the (2,2) remark
  7  Part B: the k=4 sign law                                   ([NUMERICAL])

Run:  .venv/bin/python tests/test_higher_strip_locus.py
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from mpmath import mp, mpf, log, exp, diff, findroot, e

import test_third_strip as TS
import test_tetration_derivatives as TD

mp.dps = 30

FAIL = []


def ok(cond, msg):
    if not cond:
        FAIL.append(msg)
        raise AssertionError(msg)


def sgn(x, tol=mpf('1e-18')):
    return 0 if abs(x) < tol else (1 if x > 0 else -1)


# ------------------------------------------------------------------ helpers
def kappa(q, w):
    """kappa(w) = Phi_q(w) / (w Phi_q'(w)); kappa(L) = lambda."""
    if q == 1:
        return log(w)
    return ((1 - q) * w + q * log(w)) / ((1 - q) * w + q)


def a_plus(q):
    return exp(1 / e) if q == 1 else TS.a_plus(q)


def e_of(q):
    return mpf(1) if q == 1 else TS.e_q(q)


def q_minus(a):
    """the q with a_+(q) = a (lower end of the admissible q-range when a>1)."""
    return findroot(lambda t: TS.a_plus(t) - a, mpf('0.5'))


def q_star(a):
    """the q with e_q = a (upper end of the admissible q-range when a<1)."""
    return findroot(lambda t: TS.e_q(t) - a, mpf('0.5'))


def T(q, a, h):
    if q == 1:
        return TS.regular_tetration(a).T(h)
    return TS.K_of(q, a).T(h)


_SCACHE = {}


def S_of(q, a):
    k = (mp.nstr(q, 20), mp.nstr(a, 20))
    if k not in _SCACHE:
        _SCACHE[k] = TD.strip(q, a)
    return _SCACHE[k]


def Ups(q, a, z):
    return S_of(q, a)['V'](z) / z


# ------------------------------------------------------------------- group 1
def t01_window_geometry():
    """Thm A.1: at fixed a != 1 the admissible q-interval reaches at most one endpoint."""
    n = 0
    # (i) a > 1: the interval is (q_-(a), 1]; q -> 0 is NOT admissible.
    for a_s in ['1.05', '1.2', '1.4']:
        a = mpf(a_s)
        qm = q_minus(a)
        ok(0 < qm < 1, 'q_-(%s) = %s not in (0,1)' % (a_s, qm))
        ok(abs(TS.a_plus(qm) - a) < mpf('1e-25'), 'a_+(q_-)=a at a=%s' % a_s)
        ok(TS.a_plus(qm + mpf('1e-3')) > a, 'regime A just above q_- at a=%s' % a_s)
        ok(TS.a_plus(qm - mpf('1e-3')) < a, 'regime A fails just below q_- at a=%s' % a_s)
        ok(TS.mult(1, a) > 0, 'q=1 admissible for a=%s' % a_s)      # a < e^{1/e}
        n += 1
    # (ii) e_q < a < 1: the interval is (0, q*(a)); q -> 1 is NOT admissible.
    for a_s in ['0.5', '0.8', '0.95']:
        a = mpf(a_s)
        qs = q_star(a)
        ok(0 < qs < 1, 'q*(%s) = %s not in (0,1)' % (a_s, qs))
        ok(TS.e_q(qs - mpf('1e-3')) < a < TS.a_plus(qs - mpf('1e-3')),
           'regime A just below q* at a=%s' % a_s)
        ok(TS.e_q(qs + mpf('1e-3')) > a, 'regime A fails just above q* at a=%s' % a_s)
        n += 1
    # (iii) a < 1: T_q(a,h) -> a^h as q -> 0+, and T_0 = a^h on the nose
    worst = mpf(0)
    for a_s in ['0.5', '0.8']:
        a = mpf(a_s)
        for hs in ['0.7', '2.3', '-1.4']:
            h = mpf(hs)
            prev = None
            for qs in ['1e-2', '1e-3', '1e-4']:
                d = abs(T(mpf(qs), a, h) - a ** h)
                if prev is not None:
                    ok(d < prev, 'T_q -> a^h not monotone at a=%s h=%s' % (a_s, hs))
                prev = d
            ok(prev < mpf('1e-3'), 'T_q(%s,%s) -> a^h: residual %s' % (a_s, hs, prev))
            worst = max(worst, prev)
            n += 1
    # (iv) a > 1: at the left end q -> q_-(a)+ the strip does NOT tend to a^h
    gaps = []
    for a_s in ['1.2']:
        a = mpf(a_s)
        qm = q_minus(a)
        for hs in ['0.5', '2.0']:
            h = mpf(hs)
            g = [abs(T(qm + mpf(d), a, h) - a ** h) for d in ['1e-2', '1e-3', '1e-4']]
            ok(min(g) > mpf('1e-3'),
               'a>1: T_q does approach a^h at q_- (a=%s h=%s): %s' % (a_s, hs, g))
            gaps.append(min(g))
            n += 1
    # (v) Prop A.3: without linearity in the parameter, endpoint agreement gives only Rolle.
    #     f_s(y) = lam(s) y, lam(s) = 1/2 + s(1-s)/5;  T_s(h) = lam(s)^h;  T_0 = T_1 = 2^-h.
    lam = lambda s: mpf('0.5') + s * (1 - s) / 5
    Ts = lambda s, h: lam(s) ** h
    for hstr in ['0.5', '1', '2', '-1.5']:
        h = mpf(hstr)
        ok(abs(Ts(mpf(0), h) - Ts(mpf(1), h)) < mpf('1e-25'),
           'group1 counterexample endpoints disagree at h=%s' % hstr)
        for s_s in ['0.2', '0.4', '0.7', '0.9']:
            d = diff(lambda t: Ts(t, h), mpf(s_s))
            ok(abs(d) > mpf('1e-3'), 'group1 counterexample velocity vanishes at s=%s' % s_s)
            n += 1
        ok(abs(diff(lambda t: Ts(t, h), mpf('0.5'))) < mpf('1e-20'),
           'group1 counterexample: s=1/2 is the Rolle point')
    return ('group 1: %d window-geometry checks; a<1: |T_q - a^h| -> 0 (worst %s at q=1e-4); '
            'a>1: |T_q - a^h| >= %s at the parabolic end q -> q_-(a)+; the Prop A.3 '
            'counterexample has equal endpoints and nonzero velocity off s=1/2'
            % (n, mp.nstr(worst, 3), mp.nstr(min(gaps), 3)))


# ------------------------------------------------------------------- group 2
def t02_upsilon():
    """Lem A.4 (proved, a>1): Upsilon = V/z strictly decreasing on (0,L).
       Lem A.5 (numerical, a<1): {Upsilon > ln a} is an initial interval."""
    n, mono = 0, 0
    for qs, a_s in [('0.4', '1.05'), ('0.5', '1.10'), ('0.5', '1.15'),
                    ('0.8', '1.25'), ('1', '1.2'), ('1', '1.4')]:
        q, a = mpf(qs), mpf(a_s)
        eq = e_of(q)
        ok(eq < a < a_plus(q), 'group2 (%s,%s) outside regime A' % (qs, a_s))
        L = S_of(q, a)['L']
        ok(1 < L < e, 'group2 L in (1,e): %s' % L)
        vals = [Ups(q, a, L * mpf(k) / 40) for k in range(1, 40)]
        for i in range(len(vals) - 1):
            ok(vals[i] > vals[i + 1], 'group2 Upsilon not decreasing at (%s,%s) k=%d' % (qs, a_s, i))
            n += 1
        ok(all(v > 0 for v in vals), 'group2 Upsilon > 0 on (0,L) at (%s,%s)' % (qs, a_s))
        # ingredients of the pullback proof, on f((0,L)) = (e_q, L)
        for k in range(1, 40):
            w = eq + (L - eq) * mpf(k) / 40
            ok(kappa(q, w) > 0, 'group2 kappa>0 at w=%s' % w)
            ok(diff(lambda t: kappa(q, t), w) > 0, 'group2 kappa\'>0 at w=%s' % w)
        # the crossing Upsilon(t_*) = ln a sits strictly inside (1,a)
        t_star = findroot(lambda t: Ups(q, a, t) - log(a), (1 + a) / 2)
        ok(1 < t_star < a, 'group2 t_* in (1,a): %s' % t_star)
        mono += 1
    # e_q < a < 1: Upsilon is NOT monotone, but stays below ln a past the crossing
    nonmono = 0
    for qs, a_s in [('0.4', '0.6'), ('0.5', '0.8'), ('0.6', '0.9')]:
        q, a = mpf(qs), mpf(a_s)
        ok(TS.e_q(q) < a < 1, 'group2 (%s,%s) not in lower window' % (qs, a_s))
        L = S_of(q, a)['L']
        zs = [L + (mpf(40) - L) * mpf(k) / 60 for k in range(1, 61)]
        vals = [Ups(q, a, z) for z in zs]
        if not all(vals[i] > vals[i + 1] for i in range(len(vals) - 1)):
            nonmono += 1
        t_star = findroot(lambda t: Ups(q, a, t) - log(a), (L + 1) / 2)
        ok(L < t_star < 1, 'group2 lower-window t_* in (L,1): %s' % t_star)
        ok(all(v < log(a) for z, v in zip(zs, vals) if z > t_star),
           'group2 Upsilon < ln a past t_* at (%s,%s)' % (qs, a_s))
        # the proved asymptote:  Upsilon(+oo) = ln(Phi_q(a)/(1-q)) < ln a
        asym = log(TS.Phi(q, a) / (1 - q))
        ok(asym < log(a), 'group2 asymptote < ln a at (%s,%s)' % (qs, a_s))
        ok(abs(Ups(q, a, mpf(4000)) - asym) < mpf('1e-2'),
           'group2 Upsilon(4000) vs asymptote: %s vs %s' % (Ups(q, a, mpf(4000)), asym))
    return ('group 2: Upsilon strictly decreasing on (0,L) at %d upper-window points '
            '(%d consecutive comparisons, kappa>0 and kappa\'>0 throughout); lower window: '
            '%d/3 samples show Upsilon NON-monotone yet Upsilon<ln a past t_*, '
            'asymptote ln(Phi_q(a)/(1-q))<ln a confirmed' % (mono, n, nonmono))


# ------------------------------------------------------------------- group 3
def t03_sandwich_half():
    """Thm A.6: sign(T_q(a,h) - a^h) = 0 on h in {0,1}, sign(a-1) on (0,1),
       sign(1-a) off [0,1].  PROVED for 1<a<a_+(q); NUMERICAL for e_q<a<1."""
    up, lo_ = 0, 0
    UP = [('0.4', '1.05'), ('0.5', '1.10'), ('0.5', '1.15'), ('0.7', '1.2'),
          ('0.8', '1.25'), ('1', '1.15'), ('1', '1.3'), ('1', '1.42')]
    LO = [('0.4', '0.6'), ('0.5', '0.8'), ('0.6', '0.9'), ('0.9', '0.95')]
    for qs, a_s in UP + LO:
        q, a = mpf(qs), mpf(a_s)
        ok(e_of(q) < a < a_plus(q), 'group3 (%s,%s) outside regime A' % (qs, a_s))
        S = S_of(q, a)
        hmin = S['hmin'] if a > 1 else mpf('-1e9')
        want = 1 if a > 1 else -1
        hs = ['0.1', '0.25', '0.5', '0.75', '0.9', '1.25', '1.5', '2.2', '4', '7',
              '-0.2', '-0.5', '-0.9', '-1.5', '-3']
        for hstr in hs:
            h = mpf(hstr)
            if h <= hmin + mpf('1e-6'):
                continue
            d = T(q, a, h) - a ** h
            exp_sign = want if (0 < h < 1) else -want
            ok(sgn(d, mpf('1e-22')) == exp_sign,
               'group3 sign(T-a^h) at (q=%s,a=%s,h=%s): %s' % (qs, a_s, hstr, mp.nstr(d, 8)))
            if a > 1:
                up += 1
            else:
                lo_ += 1
        for hstr in ['0', '1']:
            d = T(q, a, mpf(hstr)) - a ** mpf(hstr)
            ok(abs(d) < mpf('1e-22'), 'group3 T=a^h at h=%s (%s,%s)' % (hstr, qs, a_s))
    return ('group 3: sign(T_q(a,h) - a^h) matches the theorem at %d upper-window samples '
            '(PROVED region, incl. q=1 i.e. a^h vs a^^h) and %d lower-window samples '
            '(NUMERICAL), 0 mismatches' % (up, lo_))


# ------------------------------------------------------------------- group 4
def t04_locus_and_integer_heights():
    """Thm A.7: L_3 cap regime(A) = {h=0} u {h=1} u {a=1}.
       Thm A.8: sign d_q T_q(a,n) = sign(1-a) = sign(T_q(a,n)-a^n) for integers n>=2."""
    # (a) L_3 has no member with h not in {0,1} inside the window (q=1 slice = tetration)
    scanned = 0
    for a_s in ['1.05', '1.2', '1.3', '1.42']:
        a = mpf(a_s)
        K = TS.regular_tetration(a)
        for k in range(1, 60):
            h = mpf(-1) + mpf(9) * mpf(k) / 60           # h in (-1, 8)
            if abs(h) < mpf('1e-9') or abs(h - 1) < mpf('1e-9'):
                continue
            d = K.T(h) - a ** h
            ok(abs(d) > mpf('1e-12'), 'group4 spurious L_3 point a=%s h=%s' % (a_s, h))
            ok(sgn(d) == (1 if 0 < h < 1 else -1), 'group4 L_3 sign a=%s h=%s' % (a_s, h))
            scanned += 1
    # the nontrivial integer branches a_n (a^^(n-1)=n) all sit above e^{1/e} > a_+(q)
    branches = []
    for nn in range(2, 6):
        an = findroot(lambda t: TD.tower(nn - 1, t) - nn, mpf('1.8'))
        ok(an > exp(1 / e), 'group4 a_%d = %s not above e^{1/e}' % (nn, an))
        ok(an > a_plus(mpf('0.999')), 'group4 a_%d inside some regime A' % nn)
        branches.append(an)
    # (b) integer heights: (V3') recursion, its sign, and y_n vs a^n
    ints = 0
    for qs, a_s in [('0.4', '1.05'), ('0.5', '1.15'), ('0.5', '0.8'), ('0.6', '0.9'),
                    ('0.8', '1.25'), ('0.4', '0.6')]:
        q, a = mpf(qs), mpf(a_s)
        want = 1 if a < 1 else -1
        d, y = mpf(0), mpf(1)
        for nn in range(0, 12):
            ynew = TS.f(q, a, y)
            d = ((ynew - a * y) / (q * ((1 - q) + q / ynew))
                 + (TS.Phi(q, a) / ((1 - q) + q / ynew)) * d)
            y = ynew
            if nn + 1 >= 2:
                ok(sgn(d) == want, 'group4 sign D_%d at (%s,%s)' % (nn + 1, qs, a_s))
                ok(sgn(y - a ** (nn + 1)) == want,
                   'group4 sign(y_%d - a^%d) at (%s,%s)' % (nn + 1, nn + 1, qs, a_s))
                ints += 1
        # cross-check D_2 against a central difference of the Koenigs T
        num = diff(lambda t: TS.K_of(t, a).T(mpf(2)), q, h=mpf('1e-8'))
        d2 = (TS.f(q, a, a) - a * a) / (q * ((1 - q) + q / TS.f(q, a, a)))
        ok(abs(d2 - num) < mpf('1e-10'), 'group4 D_2 vs central difference at (%s,%s)' % (qs, a_s))
    return ('group 4: %d (a,h) scans confirm L_3 cap regime(A) is exactly {h=0,1,a=1}; '
            'the 4 nontrivial branches a_2..a_5 = %s all exceed e^{1/e}; '
            '%d integer-height samples confirm sign D_n = sign(y_n - a^n) = sign(1-a), n>=2'
            % (scanned, ', '.join(mp.nstr(b, 8) for b in branches), ints))


# ------------------------------------------------------------------- group 5
def t05_derivative_half_and_reduction():
    """[NUMERICAL] sign d_q T_q(a,h) = sign(T_q(a,h) - a^h) at real heights, and the
       exact reduction: d_q Upsilon_q(z) has a single sign change (+ -> -) on (0,L)."""
    ns = 0
    for qs, a_s in [('0.4', '1.05'), ('0.5', '1.10'), ('0.5', '1.15'), ('0.8', '1.25'),
                    ('0.4', '0.6'), ('0.5', '0.8'), ('0.6', '0.9'), ('0.9', '0.95')]:
        q, a = mpf(qs), mpf(a_s)
        S = S_of(q, a)
        hmin = S['hmin'] if a > 1 else mpf('-1e9')
        for hstr in ['-1.5', '-0.7', '0.2', '0.6', '0.9', '1.3', '2.2', '4.0']:
            h = mpf(hstr)
            if h <= hmin + mpf('0.05'):
                continue
            d = diff(lambda t: TS.K_of(t, a).T(h), q, h=mpf('1e-8'))
            gap = T(q, a, h) - a ** h
            ok(sgn(d, mpf('1e-14')) == sgn(gap, mpf('1e-22')),
               'group5 sign law at (q=%s,a=%s,h=%s): dT=%s gap=%s'
               % (qs, a_s, hstr, mp.nstr(d, 6), mp.nstr(gap, 6)))
            ns += 1
    # the reduction: d_q Upsilon changes sign exactly once on (0,L), + then -
    cross = 0
    for qs, a_s in [('0.5', '1.10'), ('0.5', '1.15'), ('0.7', '1.2')]:
        q, a = mpf(qs), mpf(a_s)
        L = S_of(q, a)['L']
        dq = mpf('1e-5')
        signs = []
        for k in range(1, 30):
            z = L * mpf(k) / 30
            dv = (Ups(q + dq, a, z) - Ups(q - dq, a, z)) / (2 * dq)
            signs.append(sgn(dv, mpf('1e-12')))
        flips = sum(1 for i in range(len(signs) - 1)
                    if signs[i] != 0 and signs[i + 1] != 0 and signs[i] != signs[i + 1])
        ok(flips == 1, 'group5 d_q Upsilon flips %d times at (%s,%s)' % (flips, qs, a_s))
        ok(signs[0] > 0 and signs[-1] < 0,
           'group5 d_q Upsilon not (+ -> -) at (%s,%s)' % (qs, a_s))
        cross += 1
    return ('group 5: sign d_qT = sign(T - a^h) at %d real-height samples, 0 mismatches; '
            'the reduction "d_q Upsilon single-crossing (+ -> -)" verified at %d (q,a) '
            'on a 29-point grid of (0,L)' % (ns, cross))


# ------------------------------------------------------------------- group 6
def t06_fourth_strip_locus():
    """Part B: T^{(4)}_q, the agreement set L_4 = {a^^y = a[5]y}, the (2,2) remark."""
    scanned, tab = 0, []
    for qs, a_s in [('0.5', '1.15'), ('1', '1.2'), ('1', '1.3'), ('1', '1.42')]:
        q, a = mpf(qs), mpf(a_s)
        ok(e_of(q) < a < a_plus(q), 'group6 (%s,%s) outside regime A' % (qs, a_s))
        S = S_of(q, a)
        p0, p1, K5, T4 = TD.fourth_strip(S, a)
        ok(abs(T4(mpf(0)) - 1) < mpf('1e-22'), 'group6 T4(0)=1')
        ok(abs(T4(mpf(1)) - a) < mpf('1e-22'), 'group6 T4(1)=a')
        ok(abs(T4(mpf(2)) - S['g'](a)) < mpf('1e-22'), 'group6 T4(2)=g_a(a)')
        tet = TS.regular_tetration(a)                    # a[4]y, independent of q
        for k in range(1, 46):
            y = mpf('-0.9') + mpf('6.9') * mpf(k) / 46
            if abs(y) < mpf('1e-9') or abs(y - 1) < mpf('1e-9'):
                continue
            d = T4(y) - tet.T(y)
            ok(abs(d) > mpf('1e-12'), 'group6 spurious agreement (%s,%s,y=%s)' % (qs, a_s, y))
            ok(sgn(d, mpf('1e-14')) == (1 if 0 < y < 1 else -1),
               'group6 sign(T4 - a^^y) at (%s,%s,y=%s): %s' % (qs, a_s, y, mp.nstr(d, 6)))
            scanned += 1
        tab.append((qs, a_s, p1, K5.lm))
    # the y=2 branch of L_4:  a[5]2 = a^^a  vs  a[4]2 = a^^2 = a^a; equal iff a=2.
    # (2,2): 2^^2 = 4 = 2[5]2 -- the fold identity, integer heights only.
    ok(abs(TD.tower(2, mpf(2)) - 4) < mpf('1e-25'), 'group6 2^^2 = 4')
    ok(abs(mpf(2) ** mpf(2) - 4) < mpf('1e-25'), 'group6 2[4]2 = 2^2 = 4')
    # inside the window a < e^{1/e} < 2 the branch is empty, because a^^. is strictly
    # increasing in the height and a < 2:  a[5]2 = a^^a < a^^2 = a[4]2.
    for a_s in ['1.05', '1.2', '1.3', '1.42']:
        a = mpf(a_s)
        tet = TS.regular_tetration(a)
        ok(tet.T(a) < tet.T(mpf(2)) - mpf('1e-6'), 'group6 a^^a < a^^2 at a=%s' % a_s)
        ok(abs(tet.T(mpf(2)) - a ** a) < mpf('1e-22'), 'group6 a^^2 = a^a at a=%s' % a_s)
    for qs in ['0.1', '0.5', '0.9', '0.999']:
        ok(a_plus(mpf(qs)) < 2, 'group6 a_+(%s) < 2' % qs)
    ok(exp(1 / e) < 2, 'group6 e^{1/e} < 2')
    return ('group 6: %d (q,a,y) scans give L_4 cap window = {y=0} u {y=1} with '
            'sign(T4 - a^^y) = + on (0,1), - off [0,1]; the y=2 branch of L_4 is a=2 '
            '(2^^2 = 4 = 2[5]2), and 2 > e^{1/e} > a_+(q) for every q, so it is outside '
            'the window; (p_1, lam_5) = %s'
            % (scanned, '; '.join('(%s,%s): %s, %s' % (q, a, mp.nstr(p, 7), mp.nstr(l, 7))
                                  for q, a, p, l in tab)))


# ------------------------------------------------------------------- group 7
def t07_k4_sign_law():
    """[NUMERICAL] Part B: sign d_q T^{(4)}_q(a,y) = sign(T^{(4)}_q(a,y) - a^^y), k=4."""
    d_q = mpf('1e-5')
    ns, worst = 0, None
    for qs, a_s in [('0.5', '1.10'), ('0.5', '1.15'), ('0.7', '1.20'),
                    ('0.8', '1.25'), ('0.9', '1.30')]:
        q, a = mpf(qs), mpf(a_s)
        ok(e_of(q) < a < a_plus(q - d_q), 'group7 (%s,%s) outside regime A' % (qs, a_s))
        T4s = {}
        for s in (-1, 0, 1):
            qq = q + s * d_q
            T4s[s] = TD.fourth_strip(S_of(qq, a), a)[3]
        tet = TS.regular_tetration(a)                 # a[4]y
        for ystr in ['-0.5', '0.2', '0.5', '0.8', '1.3', '2.0', '3.0', '5.0']:
            y = mpf(ystr)
            dv = (T4s[1](y) - T4s[-1](y)) / (2 * d_q)
            gap = T4s[0](y) - tet.T(y)
            ok(sgn(dv, mpf('1e-10')) == sgn(gap, mpf('1e-14')),
               'group7 k=4 sign law at (q=%s,a=%s,y=%s): dT4=%s gap=%s'
               % (qs, a_s, ystr, mp.nstr(dv, 6), mp.nstr(gap, 6)))
            ok(sgn(gap, mpf('1e-14')) == (1 if 0 < y < 1 else -1),
               'group7 gap pattern at (%s,%s,%s)' % (qs, a_s, ystr))
            if worst is None or abs(dv) < worst:
                worst = abs(dv)
            ns += 1
        for ystr in ['0', '1']:
            dv = (T4s[1](mpf(ystr)) - T4s[-1](mpf(ystr))) / (2 * d_q)
            ok(abs(dv) < mpf('1e-15'), 'group7 stationarity at y=%s (%s,%s)' % (ystr, qs, a_s))
            ns += 1
    return ('group 7: %d fourth-strip samples (5 (q,a) x 8 heights + 2 stationary heights each), '
            'sign d_q T4 = sign(T4 - a^^y) with 0 mismatches; smallest |d_q T4| seen = %s'
            % (ns, mp.nstr(worst, 4)))


# ------------------------------------------------------------------------ main
GROUPS = [t01_window_geometry, t02_upsilon, t03_sandwich_half,
          t04_locus_and_integer_heights, t05_derivative_half_and_reduction,
          t06_fourth_strip_locus, t07_k4_sign_law]


def main():
    lines = []
    for g in GROUPS:
        lines.append(g())
        print(lines[-1])
    print('\nhigher_strip_locus: %d/%d groups passed, %d failures'
          % (len(lines), len(GROUPS), len(FAIL)))
    return 0 if not FAIL else 1


if __name__ == '__main__':
    sys.exit(main())
