#!/usr/bin/env python
"""Numerical support for theorems/rank_velocity.md (card c749c6f2).

Phi_q(x)=(1-q)x+q ln x; A_q(a,b)=Phi^-1(Phi a+Phi b) at rank 1+q; M_q(a,b)=Phi^-1(b Phi a)
at rank 2+q; T_q(a,h) (Koenigs, regime A) at rank 3+q -- reusing tests/test_third_strip.py.

Groups: 1 closed forms vs central differences | 2 S-form == P-form | 3 zero-set scan +
sign structure | 4 zero-curve tracing, L1 cap L2 = {(2,2)} | 5 shape classification (Cor 4.4)
| 6 third-strip integer recursion (V3') and dL/dq | 7 third-strip sign scan incl. h<0 [NUMERICAL]
| 8 rank inverse rho (Thm 6.2, 6.3, 6.4) | 9 unified sign law (Sec 5.7) | 10 L3 integer
branches (Lemma 5.6).
Statement numbers refer to theorems/rank_velocity.md.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mpmath import mp, mpf, lambertw, log, exp, diff

mp.dps = 40

def al(q):        return (1 - q) / q
def Phi(q, x):    return (1 - q) * x + q * log(x)
def Phip(q, x):   return (1 - q) + q / x
def PhiInv(q, s): a = al(q); return mp.re(lambertw(a * exp(s / q)) / a)
def A(q, a, b):   return PhiInv(q, Phi(q, a) + Phi(q, b))
def M(q, a, b):   return PhiInv(q, b * Phi(q, a))

# --- the two closed forms, in both exact shapes (Thm 1.2 (V1), Thm 1.3 (V2)) -----------
def vA_S(q, a, b): y = A(q, a, b); return (y - (a + b)) / (q * Phip(q, y))
def vA_P(q, a, b): y = A(q, a, b); return log(a * b / y) / ((1 - q) * Phip(q, y))
def vM_S(q, a, b): y = M(q, a, b); return (y - a * b) / (q * Phip(q, y))
def vM_P(q, a, b): y = M(q, a, b); return (b * log(a) - log(y)) / ((1 - q) * Phip(q, y))
def vA(q, a, b):   return vA_S(q, a, b) if q >= mpf('0.5') else vA_P(q, a, b)
def vM(q, a, b):   return vM_S(q, a, b) if q >= mpf('0.5') else vM_P(q, a, b)

def L_u(a, b): return a * b * (a * b - a - b)          # no_go.md Rem 3.2 (raw clock)
def R_v(a, b): return (b - 1) * log(a) - log(b)        # no_go.md Rem 3.2 (raw clock)

def ok(cond, msg):
    if not cond: raise AssertionError(msg)

def bisect(f, lo, hi, iters=None):
    """Robust bracketed root; findroot's secant is ill-conditioned at mp.dps=40 here."""
    flo, fhi = f(lo), f(hi)
    ok(flo * fhi < 0, 'bisect: no sign change on [%s,%s] (%s,%s)' % (lo, hi, flo, fhi))
    if iters is None: iters = 4 * mp.dps + 20
    for _ in range(iters):
        mid = (lo + hi) / 2
        if f(mid) * flo <= 0: hi = mid
        else:                 lo, flo = mid, f(mid)
    return (lo + hi) / 2


def relerr(x, y):
    d = max(abs(x), abs(y))
    return abs(x - y) if d == 0 else abs(x - y) / d

# 40 (q,a,b) points used by groups 1 and 2
QAB = [(mpf(qs), mpf(a_), mpf(b_))
       for qs in ['0.1', '0.25', '0.5', '0.75', '0.9']
       for (a_, b_) in [('2', '3'), ('0.7', '4.2'), ('1.5', '1.5'), ('5', '0.2'),
                        ('0.3', '0.4'), ('9.5', '1.1'), ('1.2', '7'), ('3', '0.5')]]

# --------------------------------------------------------------- group 1
def t01_closed_forms_vs_central_differences():
    """(V1),(V2) vs numerical d/dq at 40 (q,a,b) points on each strip; rel err <= 1e-10."""
    worst = mpf(0)
    for (q, a, b) in QAB:
        d1 = diff(lambda t: A(t, a, b), q)
        d2 = diff(lambda t: M(t, a, b), q)
        for got, ref, tag in [(vA_S(q, a, b), d1, 'A/S'), (vA_P(q, a, b), d1, 'A/P'),
                              (vM_S(q, a, b), d2, 'M/S'), (vM_P(q, a, b), d2, 'M/P')]:
            e = relerr(got, ref); worst = max(worst, e)
            ok(e <= mpf('1e-10'), 'group1 %s at q=%s a=%s b=%s: rel err %s' % (tag, q, a, b, e))
    ok(len(QAB) >= 40, 'group1 needs >= 40 points, has %d' % len(QAB))
    return 'group 1: %d points x 2 strips x 2 forms, worst rel err %s' % (len(QAB), mp.nstr(worst, 3))

# --------------------------------------------------------------- group 2
def t02_two_forms_agree_and_endpoints():
    """S-form == P-form exactly (Rem 1.7); endpoint limits are the no-go kernels (Prop 1.6)."""
    worst = mpf(0)
    for (q, a, b) in QAB:
        worst = max(worst, relerr(vA_S(q, a, b), vA_P(q, a, b)),
                    relerr(vM_S(q, a, b), vM_P(q, a, b)))
    ok(worst <= mpf('1e-30'), 'group2 S/P mismatch %s' % worst)
    for (a, b) in [(mpf(2), mpf(3)), (mpf('0.7'), mpf('4.2')), (mpf(5), mpf('0.2'))]:
        q0, q1 = mpf('1e-12'), 1 - mpf('1e-12')
        ok(relerr(vA_P(q0, a, b), log(a * b / (a + b))) < mpf('1e-9'), 'group2 A q->0')
        ok(relerr(vA_S(q1, a, b), L_u(a, b)) < mpf('1e-9'), 'group2 A q->1 = L_u')
        ok(relerr(vM_P(q0, a, b), R_v(a, b)) < mpf('1e-9'), 'group2 M q->0 = R_v')
        ok(relerr(vM_S(q1, a, b), a**b * (a**b - a * b)) < mpf('1e-9'), 'group2 M q->1')
    return 'group 2: S==P to %s; all 4 endpoint reductions (incl. L_u, R_v) confirmed' % mp.nstr(worst, 3)

# --------------------------------------------------------------- group 3
def t03_zero_set_scan():
    """Thm 2.1 / Thm 4.1: sign(velocity) == sign(ab-a-b) resp. sign(a^b-ab) on (0,10)^2."""
    dps = mp.dps; mp.dps = 25
    try:
        qs = [mpf(k) / 10 for k in range(1, 10)]
        N = 40
        grid = [mpf(10) * (i + mpf('0.5')) / N for i in range(N)]
        bad1 = bad2 = 0; n = 0
        for q in qs:
            for a in grid:
                for b in grid:
                    n += 1
                    g = a * b - (a + b)
                    if abs(g) > mpf('1e-12') and (vA(q, a, b) > 0) != (g > 0): bad1 += 1
                    h = a**b - a * b
                    if abs(h) > mpf('1e-12') and (vM(q, a, b) > 0) != (h > 0): bad2 += 1
        ok(bad1 == 0 and bad2 == 0, 'group3 sign mismatches: %d / %d' % (bad1, bad2))
    finally:
        mp.dps = dps
    return 'group 3: %d points/strip, 0 sign mismatches on both strips' % n

# --------------------------------------------------------------- group 4
def t04_zero_curves_and_intersection():
    """Trace {velocity=0} from a displaced start; compare with L1, L2. Lemma 2.5."""
    worst = mpf(0)
    for q in [mpf('0.1'), mpf('0.5'), mpf('0.9')]:
        for a in [mpf('1.2'), mpf('1.5'), mpf(2), mpf(3), mpf(8)]:
            b0 = a / (a - 1)                                   # L1
            r = bisect(lambda b: vA(q, a, b), b0 / 2, b0 * 3)
            worst = max(worst, abs(r - b0))
        for b in [mpf('1.5'), mpf(2), mpf(3), mpf(5)]:
            a0 = b**(1 / (b - 1))                              # L2 principal branch
            r = bisect(lambda a: vM(q, a, b), a0 / 2, a0 * 2)
            worst = max(worst, abs(r - a0))
        for a in [mpf('0.4'), mpf(2), mpf(7)]:                 # L2 branch b=1
            ok(abs(vM(q, a, mpf(1))) < mpf('1e-30'), 'group4 b=1 branch of L2')
        # Rem 0.1/0.2: the LOWER half of L2 (b<1), missing from characterization.md's L2
        for bs in ['0.2', '0.5', '0.8', '0.95']:
            b = mpf(bs); a0 = b**(1 / (b - 1))
            ok(abs(a0**b - a0 * b) < mpf('1e-30'), 'group4 lower L2 branch b=%s' % bs)
            ok(a0 > mp.e, 'group4 lower branch has a>e (b=%s): %s' % (bs, a0))
            ok(abs(vM(q, a0, b)) < mpf('1e-28'), 'group4 velocity=0 on lower L2 branch b=%s' % bs)
        four, half = mpf(4), mpf('0.5')                        # the witness (4, 1/2)
        ok(four**half == 2 and four * half == 2, 'group4 (4,1/2) in L2')
        ok(abs(M(q, four, half) - 2) < mpf('1e-28') and abs(vM(q, four, half)) < mpf('1e-28'),
           'group4 (4,1/2) stationary but has b<1')
    ok(worst < mpf('1e-20'), 'group4 zero curves off locus by %s' % worst)
    # L1 cap L2 = {(2,2)} (Lemma 2.5): g(t)=(1/t-1)ln(1+t)+ln t has its only zero at t=1
    def g(t): return (1 / t - 1) * log(1 + t) + log(t)
    ok(abs(g(mpf(1))) < mpf('1e-35'), 'group4 g(1)=0')
    for t in ['0.01', '0.2', '0.5', '0.9']:  ok(g(mpf(t)) < 0, 'group4 g<0 below 1')
    for t in ['1.1', '2', '5', '50', '1000']: ok(g(mpf(t)) > 0, 'group4 g>0 above 1')
    for q in [mpf('0.2'), mpf('0.6')]:                          # (2,2) stationary on both strips
        ok(abs(vA(q, mpf(2), mpf(2))) < mpf('1e-30') and abs(vM(q, mpf(2), mpf(2))) < mpf('1e-30'),
           'group4 (2,2) stationary')
        ok(abs(A(q, mpf(2), mpf(2)) - 4) < mpf('1e-30') and abs(M(q, mpf(2), mpf(2)) - 4) < mpf('1e-30'),
           'group4 2[r]2=4')
    return 'group 4: zero curves = L1,L2 to %s, q-independent; L1 cap L2={(2,2)}; 2[r]2=4' % mp.nstr(worst, 3)

# --------------------------------------------------------------- group 5
def t05_shapes():
    """Cor 4.4: the four global shapes on [1,3] all occur, and the table values are right."""
    rows = [('3','4','+','+'), ('0.5','0.5','-','+'), ('3','0.5','-','+'), ('4','1.2','-','+'),
            ('1.5','3','0','-'), ('3','1.5','0','+'), ('0.3','5','-','-'), ('6','1.1','-','+'),
            ('2.5','2.5','+','+'), ('10','0.4','-','-'), ('1.2','7','+','-')]
    seen = set()
    for (a_, b_, s1, s2) in rows:
        a, b = mpf(a_), mpf(b_)
        g, h = a * b - (a + b), a**b - a * b
        def sg(x): return '0' if abs(x) < mpf('1e-30') else ('+' if x > 0 else '-')
        ok(sg(g) == s1 and sg(h) == s2, 'group5 (%s,%s): got (%s,%s) want (%s,%s)'
           % (a_, b_, sg(g), sg(h), s1, s2))
        seen.add((s1, s2))
        for q in [mpf('0.3'), mpf('0.8')]:                     # velocities match the signs
            ok(sg(vA(q, a, b)) == s1 and sg(vM(q, a, b)) == s2, 'group5 velocity sign (%s,%s)' % (a_, b_))
    for want in [('+', '+'), ('-', '-'), ('-', '+'), ('+', '-')]:
        ok(want in seen, 'group5 missing shape %s' % (want,))
    return 'group 5: all four shapes realized (incl. Lambda at (1.2,7)); 11 rows verified'

# --------------------------------------------------------------- groups 6, 7 (third strip)
def _third_strip():
    import test_third_strip as T3
    return T3

def t06_third_strip_integer_recursion():
    """Prop 5.4 (V3') vs central differences of the Koenigs T; Rem 5.5 for dL/dq."""
    dps = mp.dps; mp.dps = 30
    try:
        T3 = _third_strip()
        worst = mpf(0)
        for (qs, as_) in [('0.5', '0.8'), ('0.5', '1.15'), ('0.4', '0.5')]:
            q, a = mpf(qs), mpf(as_)
            ok(T3.e_q(q) < a < T3.a_plus(q), 'group6 %s,%s not in regime A' % (qs, as_))
            K = T3.K_of(q, a)
            d, y = mpf(0), mpf(1)                    # D_0 = 0, y_0 = 1
            for n in range(0, 4):
                ynew = M(q, a, y)
                d = vM_S(q, a, y) + (Phi(q, a) / Phip(q, ynew)) * d
                y = ynew
                num = diff(lambda t: T3.K_of(t, a).T(mpf(n + 1)), q, h=mpf('1e-8'))
                worst = max(worst, abs(d - num))
                ok(abs(d - num) < mpf('1e-12'), 'group6 D_%d at (%s,%s): %s vs %s' % (n + 1, qs, as_, d, num))
            # Rem 5.5: D_n -> dL/dq = -(a-1)L^2 / (q^2 (1 - ln L))
            L = T3.Lfix(q, a)
            dL = -(a - 1) * L**2 / (q**2 * (1 - log(L)))
            for _ in range(2000):        # error decays like lam^n; lam ~ 0.79 here
                ynew = M(q, a, y); d = vM_S(q, a, y) + (Phi(q, a) / Phip(q, ynew)) * d; y = ynew
            ok(relerr(d, dL) < mpf('1e-15'), 'group6 D_n -> dL/dq at (%s,%s): %s vs %s' % (qs, as_, d, dL))
            ok((dL > 0) == (a < 1), 'group6 sign(dL/dq) = sign(1-a)')
        ok(abs(diff(lambda t: T3.K_of(t, mpf('0.8')).T(mpf(0)), mpf('0.5'), h=mpf('1e-8'))) < mpf('1e-20'),
           'group6 D_0 = 0')
    finally:
        mp.dps = dps
    return 'group 6: (V3\') matches numeric dT/dq to %s at 3 params x n=1..4; D_n -> dL/dq' % mp.nstr(worst, 3)

def t07_third_strip_sign_scan():
    """[NUMERICAL] Sec 5.5: sign(dT/dq) = 0 at h in {0,1}; sign(a-1) on (0,1); sign(1-a) for h>1."""
    dps = mp.dps; mp.dps = 30
    try:
        T3 = _third_strip()
        n = 0
        for qs in ['0.4', '0.5', '0.6']:
            q = mpf(qs); lo, hi = T3.e_q(q), T3.a_plus(q)
            for frac in ['0.15', '0.4', '0.7', '0.9']:
                a = lo + (hi - lo) * mpf(frac)
                if abs(a - 1) < mpf('0.02'): continue
                want_in = 1 if a > 1 else -1
                for hs in ['0.25', '0.5', '0.75']:
                    d = diff(lambda t: T3.K_of(t, a).T(mpf(hs)), q, h=mpf('1e-8')); n += 1
                    ok((d > 0) == (want_in > 0), 'group7 h=%s a=%s sign' % (hs, a))
                for hs in ['-1.5', '-0.5', '1.5', '2.5']:   # h<0 behaves like h>1 (Sec 5.5)
                    d = diff(lambda t: T3.K_of(t, a).T(mpf(hs)), q, h=mpf('1e-8')); n += 1
                    ok((d > 0) == (want_in < 0), 'group7 h=%s a=%s sign' % (hs, a))
                for hs in ['0', '1']:
                    d = diff(lambda t: T3.K_of(t, a).T(mpf(hs)), q, h=mpf('1e-8')); n += 1
                    ok(abs(d) < mpf('1e-20'), 'group7 h=%s not stationary' % hs)
    finally:
        mp.dps = dps
    return ('group 7: %d third-strip samples (incl. h<0), sign pattern of Sec 5.5 holds '
            'with no exception' % n)

# --------------------------------------------------------------- group 8
def t08_rank_inverse():
    """Thm 6.2: recover r from (a,b, a[r]b) on both strips. Thm 6.3: collapse at (2,2,4)."""
    worst = mpf(0); n = 0
    pairs = [('2', '3'), ('0.7', '4.2'), ('5', '0.2'), ('1.2', '7'), ('3', '0.5'), ('0.3', '0.4')]
    for (a_, b_) in pairs:
        a, b = mpf(a_), mpf(b_)
        for qs in ['0.2', '0.55', '0.85']:
            q = mpf(qs)
            for (op, vel, i) in [(A, vA, 1), (M, vM, 2)]:
                nval = op(q, a, b)
                r = bisect(lambda t: op(t, a, b) - nval, mpf('1e-6'), 1 - mpf('1e-6')) + i
                worst = max(worst, abs(r - (i + q))); n += 1
                ok(abs(r - (i + q)) < mpf('1e-20'), 'group8 strip%d (%s,%s) q=%s' % (i, a_, b_, qs))
                # d rho / dn = 1 / velocity  (Thm 6.2(2))
                drho = q * Phip(q, nval) / (nval - (a + b) if i == 1 else nval - a * b)
                ok(relerr(drho, 1 / vel(q, a, b)) < mpf('1e-25'), 'group8 drho/dn strip%d' % i)
                # domain: n strictly inside I_i  (Cor 4.3)
                e0, e1 = ((a + b, a * b) if i == 1 else (a * b, a**b))
                ok(min(e0, e1) < nval < max(e0, e1), 'group8 sandwich strip%d' % i)
                # Thm 6.4 (6.1): rational closed form q = P/(P-Q), and P*Q < 0 <=> q in (0,1)
                P, Q = ((a + b - nval, log(a * b / nval)) if i == 1
                        else (a * b - nval, b * log(a) - log(nval)))
                ok(relerr(P / (P - Q), q) < mpf('1e-30'), 'group8 (6.1) strip%d (%s,%s)' % (i, a_, b_))
                ok(P * Q < 0, 'group8 (6.1) domain criterion PQ<0 strip%d' % i)
    ok(n >= 20, 'group8 needs >= 20 recovery points, has %d' % n)
    # Thm 6.3: at (2,2) the fiber over 4 is the whole strip, and empty otherwise
    for q in [mpf('0.05'), mpf('0.5'), mpf('0.95')]:
        ok(abs(A(q, mpf(2), mpf(2)) - 4) < mpf('1e-30'), 'group8 (2,2,4) collapse strip1')
        ok(abs(M(q, mpf(2), mpf(2)) - 4) < mpf('1e-30'), 'group8 (2,2,4) collapse strip2')
    for nv in ['3.999', '4.001']:
        ok(all(abs(A(mpf(qs), mpf(2), mpf(2)) - mpf(nv)) > mpf('1e-4') for qs in ['0.1', '0.5', '0.9']),
           'group8 (2,2) fiber empty off n=4')
    two = mpf(2)
    P, Q = two + two - 4, log(two * two / 4)                  # on L1 with y = 4: P = Q = 0  (0/0)
    ok(P == 0 and Q == 0, 'group8 (2,2,4) is the 0/0 case of (6.1)')
    P2, Q2 = two * two - 4, two * log(two) - log(4)           # on L2 with y = 4: P = Q = 0
    ok(P2 == 0 and abs(Q2) < mpf('1e-35'), 'group8 (2,2,4) 0/0 on strip 2')
    Pe, Qe = two + two - mpf('4.001'), log(4 / mpf('4.001'))  # off the value: P != Q, q outside (0,1)
    ok(Pe * Qe > 0, 'group8 (2,2,n!=4) empty fiber: PQ>0 so q not in (0,1)')
    return ('group 8: %d rank recoveries (both strips) to %s; (6.1) rational form + PQ<0 criterion '
            'verified; (2,2,4) is 0/0, (2,2,n!=4) empty' % (n, mp.nstr(worst, 3)))

# --------------------------------------------------------------- group 9
def t09_unified_sign_law():
    """Sec 5.7: sign d_q(a[k+q]b) == sign(a[k+q]b - a[k]b). PROVED k=1,2; NUMERICAL k=3."""
    n = 0
    for (q, a, b) in QAB:                                   # k=1,2 (dense, cheap)
        y1 = A(q, a, b); y2 = M(q, a, b); n += 2
        ok((vA(q, a, b) > 0) == (y1 - (a + b) > 0) or abs(y1 - (a + b)) < mpf('1e-30'),
           'group9 k=1 at (%s,%s,%s)' % (q, a, b))
        ok((vM(q, a, b) > 0) == (y2 - a * b > 0) or abs(y2 - a * b) < mpf('1e-30'),
           'group9 k=2 at (%s,%s,%s)' % (q, a, b))
        # second form: sign == sign(a[k+1]b - a[k+q]b)  (the strict sandwich)
        ok((vA(q, a, b) > 0) == (a * b - y1 > 0) or abs(a * b - y1) < mpf('1e-30'), 'group9 k=1 rhs2')
        ok((vM(q, a, b) > 0) == (a**b - y2 > 0) or abs(a**b - y2) < mpf('1e-30'), 'group9 k=2 rhs2')
    dps = mp.dps; mp.dps = 30
    try:
        T3 = _third_strip(); m = 0
        for qs in ['0.3', '0.45', '0.6', '0.75']:           # k=3 (Koenigs)
            q = mpf(qs); lo, hi = T3.e_q(q), T3.a_plus(q)
            for frac in ['0.1', '0.3', '0.5', '0.7', '0.9']:
                a = lo + (hi - lo) * mpf(frac)
                if abs(a - 1) < mpf('0.005'): continue
                K = T3.K_of(q, a)
                for hs in ['-1.5', '-0.7', '0.2', '0.6', '0.9', '1.3', '2.2', '4.0']:
                    h = mpf(hs); y = K.T(h)
                    d = diff(lambda t: T3.K_of(t, a).T(h), q, h=mpf('1e-7'))
                    g = y - a**h; m += 1
                    if abs(g) < mpf('1e-20'): continue
                    ok((d > 0) == (g > 0), 'group9 k=3 q=%s a=%s h=%s' % (qs, a, hs))
    finally:
        mp.dps = dps
    return 'group 9: unified sign law, k=1,2 at %d checks [PROVED], k=3 at %d samples [NUMERICAL]' % (n * 2, m)

# --------------------------------------------------------------- group 10
def t10_L3_integer_branches():
    """Lemma 5.6: integer-h members of L3 solve a^^(h-1)=h; all have a > e^{1/e} > a_+(q)."""
    from mpmath import findroot
    T3 = _third_strip()
    def tet(a, k):
        y = mpf(1)
        for _ in range(k): y = a**y
        return y
    eie = mp.e**(1 / mp.e)
    roots = {}
    for h in [2, 3, 4, 5]:
        r = findroot(lambda a: tet(a, h - 1) - h, mpf('1.8'))
        roots[h] = r
        ok(abs(tet(r, h - 1) - h) < mpf('1e-25'), 'group10 root h=%d' % h)
        ok(abs(r**h - tet(r, h)) < mpf('1e-22'), 'group10 a^h = a^^h at h=%d' % h)
        ok(r > eie, 'group10 a_%d = %s not > e^(1/e)' % (h, r))
        for qs in ['0.1', '0.5', '0.9', '0.999']:
            ok(r > T3.a_plus(mpf(qs)), 'group10 a_%d inside regime A at q=%s' % (h, qs))
    ok(abs(roots[2] - 2) < mpf('1e-25'), 'group10 a_2 = 2')
    ok(roots[2] > roots[3] > roots[4] > roots[5] > eie, 'group10 a_h decreasing to e^(1/e)')
    # the proof's engine: a <= e^{1/e} => tower bounded by e < 3
    for as_ in ['1.1', '1.3', '1.44', '1.4446']:
        a = mpf(as_)
        ok(tet(a, 200) < mp.e + mpf('1e-12'), 'group10 tower bound at a=%s' % as_)
    return 'group 10: a_h = %s, %s, %s, %s; all > e^(1/e) > a_+(q), so none in regime A' % tuple(
        mp.nstr(roots[h], 12) for h in [2, 3, 4, 5])

# --------------------------------------------------------------------------- driver
GROUPS = [t01_closed_forms_vs_central_differences, t02_two_forms_agree_and_endpoints,
          t03_zero_set_scan, t04_zero_curves_and_intersection, t05_shapes,
          t06_third_strip_integer_recursion, t07_third_strip_sign_scan, t08_rank_inverse,
          t09_unified_sign_law, t10_L3_integer_branches]

def main():
    only = sys.argv[1:] 
    fails = []
    for g in GROUPS:
        if only and not any(o in g.__name__ for o in only): continue
        try:
            print('PASS  %s' % g())
        except Exception as exc:
            fails.append((g.__name__, exc)); print('FAIL  %s: %s' % (g.__name__, exc))
    print('\n%d/%d groups passed (theorems/rank_velocity.md, card c749c6f2)'
          % (len(GROUPS) - len(fails), len(GROUPS)))
    return 1 if fails else 0

if __name__ == '__main__':
    sys.exit(main())
