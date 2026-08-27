#!/usr/bin/env python
"""Numerical support for theorems/complex_rank.md (card 97c1d019).

Phi_q(x)=(1-q)x+q ln x, alpha=(1-q)/q; strip 1 (rank 1+q) A_q(a,b)=W(alpha*ab*e^{alpha(a+b)})/alpha,
strip 2 (rank 2+q) M_q(a,b)=W(alpha*a^b*e^{alpha*ab})/alpha.  s=a+b, p=ab.

Groups: 1 branch-point formulas (BP-A)/(BP-M) vs root-finding, >=10 pairs (Thm 2.1, Cor 2.2)
      | 2 accumulation |q_k| ~ s/(2 pi |k|) (Thm 2.5)
      | 3 germ holomorphic at q=0; exact Lambert index list; Thm 2.8(1) corrected form AND the (10,10)
          counterexample that falsifies its old q-form (Thm 2.6, Rem 2.7, Thm 2.8(1))
      | 4 D(2,2): real trace (0,4/3), membership, cusp/tip/inscribed disc (Thms 3.3-3.5, Rem 3.6)
      | 5 A-monodromy: on-locus loops RETURN to 1e-12 (>=4 pairs), off-locus SWAP (>=4 pairs),
          loop about both returns, Omega-admissibility incl. the (10,10) failure (Thms 4.4, 4.5, Rem 4.5a)
      | 6 M-monodromy on the FULL locus {a^b=ab}, both branches incl. b<1 witnesses (Def 1.3, Cor 4.6)
      | 7 corner Taylor coefficients c1..c3, d1..d3; Gamma; the two C^2 points; the algebraic reduction
          3p^2-ps-4p+2=0 of the second branch (Thms 5.3-5.6, Prop 5.6a, Cor 5.6b)
      | 8 L1 cap L2 = {(2,2)} in (a,b)-coordinates (Thm 5.7, Rem 5.8)
      | 9 REDUCED interval-arithmetic certificate of "exactly two C^2 points": g_+ > 0 on (1/3,inf),
          g_- has exactly one zero, enclosure of (a2,b2)  (sec 5.4': Lem 5.6c-5.6e, Prop 5.6f, Thm 5.6g).
Statement numbers refer to theorems/complex_rank.md (revised after referee round 1, 2026-08-26).
Run: .venv/bin/python tests/test_complex_rank.py
"""
import sys
from fractions import Fraction as F
import numpy as np
from mpmath import mp, mpf, mpc, lambertw, log, exp, pi, findroot, nstr, nint, im, re, sqrt

mp.dps = 30

def al(q):        return (1 - q) / q
def zA(q, a, b):  A = al(q); return A * a * b * exp(A * (a + b))
def zM(q, a, b):  A = al(q); return A * mpf(a) ** b * exp(A * a * b)
def A_pr(q, a, b, k=0): A = al(q); return lambertw(zA(q, a, b), k) / A
def M_pr(q, a, b, k=0): A = al(q); return lambertw(zM(q, a, b), k) / A

def ok(cond, msg):
    if not cond: raise AssertionError(msg)

# ---- the germ: solve alpha*y + ln y = rhs by Newton from a warm start (analytic continuation) ----
def germ(q, a, b, y0, kind='A'):
    A = al(q)
    rhs = A * (a + b) + log(mpc(a) * b) if kind == 'A' else A * (a * b) + b * log(mpc(a))
    return findroot(lambda y: A * y + log(y) - rhs, y0)

L1 = [(2, 2), (3, mpf(3) / 2), (5, mpf(5) / 4), (mpf(6) / 5, 6), (mpf(9) / 4, mpf(9) / 5)]   # (a-1)(b-1)=1
def l2_pair(b):  b = mpf(b); return (b ** (1 / (b - 1)), b)                                   # a^{b-1}=b
# Def 1.3 (widened in referee round 1): L2 is the FULL zero set {a^b = ab}, which also has a b<1 branch.
def l2_lower(b):
    b = mpf(b); return (findroot(lambda a: a ** b - a * b, mpf(2) if b > mpf('0.5') else mpf(5)), b)
L2 = [l2_pair(4), l2_pair(3), l2_pair(2.5), l2_pair(6), (2, 2)]
L2_LOW = [(mpf(4), mpf('0.5')), l2_lower('0.2'), l2_lower('0.8'), l2_lower('0.95')]
OFF = [(2, 3), (2, 5), (mpf(3) / 2, 4), (mpf(17) / 10, mpf(41) / 10), (3, 3), (mpf(1) / 2, 4)]

# ============================================================ group 1
def t01_branch_point_formulas():
    """Thm 2.1(2), Cor 2.2: q_k = s/(s+W_k(-s/(ep))) hits z=-1/e; and z has a simple zero only at q=1."""
    pairs = L1 + OFF + [(mpf(7) / 10, mpf(2) / 5), (4, 4), (1, 3), (mpf(1) / 4, mpf(1) / 3)]
    ok(len(pairs) >= 10, 'group1 needs >= 10 (a,b), has %d' % len(pairs))
    worst = mpf(0); n = 0
    for (a, b) in pairs:
        a, b = mpf(a), mpf(b); s, p = a + b, a * b
        for k in (-3, -2, -1, 0, 1, 2, 3):
            qk = s / (s + lambertw(-s / (mp.e * p), k))
            ok(abs(qk) > mpf('1e-12') and abs(qk - 1) > mpf('1e-12'), 'group1 q_k hit 0 or 1')
            worst = max(worst, abs(zA(qk, a, b) + 1 / mp.e)); n += 1
            qkM = a * b / (a * b + lambertw(-a * b / (mp.e * a ** b), k))
            worst = max(worst, abs(zM(qkM, a, b) + 1 / mp.e)); n += 1
        # z_A has exactly one zero, simple, at q=1
        ok(abs(zA(mpf(1), a, b)) < mpf('1e-40'), 'group1 z_A(1) != 0')
        ok(abs(mp.diff(lambda t: zA(t, a, b), mpf(1))) > mpf('1e-6'), 'group1 zero at q=1 not simple')
        # finiteness proof check: p < e^{s-1} strictly
        ok(p < exp(s - 1), 'group1 p >= e^{s-1} at (%s,%s)' % (a, b))
    return 'group 1: %d branch points (A and M, >=10 pairs, k=-3..3): |z(q_k)+1/e| <= %s' % (n, nstr(worst, 3))

# ============================================================ group 2
def t02_accumulation_rate():
    """Thm 2.5: |q_k| ~ s/(2 pi |k|), arg q_k -> -+ pi/2."""
    lines = []
    for (a, b) in [(2, 2), (2, 3), (mpf(1) / 2, 4)]:
        a, b = mpf(a), mpf(b); s, p = a + b, a * b
        prev = None
        for k in (1, 2, 5, 10, 50, 200, 2000):
            qk = s / (s + lambertw(-s / (mp.e * p), k))
            ratio = abs(qk) / (s / (2 * pi * k))
            if prev is not None: ok(ratio > prev, 'group2 ratio not increasing at k=%d' % k)
            prev = ratio
            if k == 2000:
                ok(abs(ratio - 1) < mpf('1e-3'), 'group2 rate off at k=2000: %s' % nstr(ratio, 6))
                ok(abs(mp.arg(qk) + pi / 2) < mpf('1e-2'), 'group2 arg q_k -> -pi/2 fails')
                lines.append('(%s,%s) k=2000 ratio=%s' % (nstr(a, 4), nstr(b, 4), nstr(ratio, 8)))
        # only finite accumulation point is 0
        ok(abs(s / (s + lambertw(-s / (mp.e * p), 100000))) < mpf('1e-4'), 'group2 q_k not -> 0')
    return 'group 2: |q_k| / (s/2pi k) -> 1 and arg -> -pi/2:  ' + '; '.join(lines)

# ============================================================ group 3
def t03_germ_holomorphic_at_zero():
    """Thm 2.6 / Rem 2.7 / Thm 2.8(1): loop |q|=rho about 0 returns; Lambert index swings."""
    worst = mpf(0); tested = 0
    for (a, b, rho) in [(2, 3, '0.05'), (2, 3, '0.15'), (2, 2, '0.10'), (mpf(3)/2, 4, '0.08'),
                        (mpf(7)/10, mpf(2)/5, '0.05'), (5, mpf(5)/4, '0.12')]:
        a, b, rho = mpf(a), mpf(b), mpf(rho); N = 400
        y = germ(mpc(rho), a, b, a + b); y0 = y
        for j in range(1, N + 1):
            y = germ(rho * exp(2j * pi * j / N), a, b, y)
        worst = max(worst, abs(y - y0)); tested += 1
        ok(abs(y - y0) < mpf('1e-20'), 'group3 germ loop |q|=%s at (%s,%s) did not return: %s'
           % (rho, a, b, nstr(abs(y - y0), 3)))
    # Rem 2.7: the exact Lambert index sequence (referee round 1 fix: the previous list, built from
    # nint(Im(alpha*y)/2pi), was wrong in three places; the sheet is found by nearest W_k value).
    a, b, rho = mpf(2), mpf(3), mpf('0.15'); ks = []; y = a + b
    for j in range(12):
        q = rho * exp(2j * pi * j / 12); y = germ(q, a, b, y if j else a + b)
        W = al(q) * y; best = None
        for kk in range(-9, 10):
            d = abs(lambertw(zA(q, a, b), kk) - W)
            if best is None or d < best: best, bk = d, kk
        ok(best < mpf('1e-20'), 'group3 no sheet matches the germ at step %d: %s' % (j, nstr(best, 3)))
        ks.append(bk)
    ok(ks == [0, -3, -5, -6, -5, -3, -1, 3, 5, 6, 5, 3], 'group3 index list = %s' % ks)
    ok(0 not in ks[1:], 'group3 index should never return to 0 mid-loop')
    # Thm 2.8(1) AS CORRECTED: |w_k| <= r0 puts q_k inside the Thm 2.6 disc.
    for (a, b) in [(2, 3), (2, 2), (mpf(1)/2, 4)]:
        a, b = mpf(a), mpf(b); s_, p_ = a + b, a * b
        r0 = min(s_ / (2 * (abs(log(p_ / s_)) + log(2))), s_ / 4)
        ok(r0 <= s_ / 4, 'group3 r0 > s/4')                      # the old min{} was vacuous
        seen = 0
        for k in (5, 20, 100, 500):
            qk = s_ / (s_ + lambertw(-s_ / (mp.e * p_), k)); wk = qk / (1 - qk)
            if abs(wk) <= r0: seen += 1
        ok(seen == 4, 'group3 only %d of 4 large-k branch points satisfy |w_k| <= r0' % seen)
    # regression: the OLD form of Thm 2.8(1) is FALSE at (10,10) (referee counterexample)
    a = b = mpf(10); s_, p_ = a + b, a * b
    r0 = min(s_ / (2 * (abs(log(p_ / s_)) + log(2))), s_ / 4)
    q0 = s_ / (s_ + lambertw(-s_ / (mp.e * p_), 0))
    ok(abs(q0 - mpf('1.00399984303')) < mpf('1e-10'), 'group3 (10,10) q_0 = %s' % nstr(q0, 14))
    ok(abs(q0) < min(r0 / 2, s_ / 8), 'group3 (10,10) should satisfy the OLD hypothesis')
    ok(abs(-1 / al(q0) - mpf('251.009810864')) < mpf('1e-8'), 'group3 (10,10) collision value')
    ok(abs(q0 / (1 - q0)) > r0, 'group3 (10,10) must FAIL the corrected |w|<=r0 hypothesis')
    y = s_
    for q in ['0.5', '0.9', '1.0', '1.003', '1.0039', '1.00399984']:
        y = germ(mpf(q), a, b, y)
    ok(abs(y - mpf('250.7141955')) < mpf('1e-4'), 'group3 (10,10) germ ran to %s' % nstr(y, 12))
    return ('group 3: %d germ loops about q=0 return, max |Delta| = %s; Lambert index on |q|=0.15 runs %s; '
            'Thm 2.8(1) corrected-form holds and OLD form falsified at (10,10)'
            % (tested, nstr(worst, 3), ks))

# ============================================================ group 4
def in_R0(w):
    """Interior of ran W_0 (Corless et al. sec.4): |Im w|<pi and Re w > -Im w cot(Im w)."""
    w = mpc(w); eta = im(w)
    if abs(eta) >= pi: return False
    bnd = mpf(-1) if eta == 0 else -eta / mp.tan(eta)
    return re(w) > bnd

def t04_domain_D22():
    """Thms 3.3-3.5, Rem 3.6: D(2,2) real trace (0,4/3); cusp, tip, inscribed disc; A == 4 on D."""
    C = mpf(4); qs = C / (C - 1)
    ok(abs(qs - mpf(4) / 3) < mpf('1e-40'), 'group4 q* != 4/3')
    # real trace: A_q(2,2)=4 exactly on (0,4/3), and != 4 just past it
    for q in ['0.05', '0.25', '0.5', '0.8', '0.999', '1.0000001', '1.2', '1.3', '1.3333333']:
        ok(abs(A_pr(mpf(q), 2, 2) - 4) < mpf('1e-22'), 'group4 A_%s(2,2) != 4' % q)
        ok(in_R0(C * al(mpf(q))), 'group4 membership test disagrees at q=%s' % q)
    # q=1 exactly: the Lambert form is 0/0 (apparent, Thm 5.1); the germ is 4
    ok(abs(germ(mpc('1.0'), mpf(2), mpf(2), mpf(4)) - 4) < mpf('1e-25'), 'group4 germ at q=1 != 4')
    for q in ['1.34', '1.5', '2.0']:
        ok(abs(A_pr(mpf(q), 2, 2) - 4) > mpf('1e-3'), 'group4 principal branch still 4 at q=%s' % q)
        ok(not in_R0(C * al(mpf(q))), 'group4 membership test disagrees at q=%s' % q)
    ok(not in_R0(C * al(mpf('-0.5'))), 'group4 q<0 should be outside D')
    # referee round 1 fix 3: the principal value at q=1.5 is 2.182420066242999..., not 2.18239
    v15 = A_pr(mpf('1.5'), 2, 2)
    ok(abs(v15 - mpf('2.182420066242999')) < mpf('1e-14'), 'group4 A_1.5(2,2) = %s' % nstr(v15, 18))
    q15 = mpf('1.5'); res = lambda y: al(q15) * y + log(y) - (al(q15) * 4 + log(mpf(4)))
    ok(abs(res(mpf('2.18239'))) > mpf('1e-8'), 'group4 old numeral should have a visible residual')
    ok(abs(res(v15)) < mpf('1e-20'), 'group4 corrected numeral residual too big')
    # Rem 3.6 (S2): 4 is STILL a solution past q*, but on the W_{-1} branch
    for q in ['1.5', '2.0', '5.0']:
        q = mpf(q); Phi = lambda x: (1 - q) * x + q * log(x)
        ok(abs(Phi(mpf(4)) - 2 * Phi(mpf(2))) < mpf('1e-25'), 'group4 Phi_q(4) != 2 Phi_q(2) at q=%s' % q)
        ok(abs(A_pr(q, 2, 2, -1) - 4) < mpf('1e-25'), 'group4 W_{-1} does not give 4 at q=%s' % q)
        ok(mpf(4) > -1 / al(q), 'group4 4 should exceed the critical point past q*')
    # Thm 3.4: boundary as Mobius image; cusp at 0, tip at 4/3, inscribed disc |q-2/3|<2/3
    worst = mpf(0); mx = mpf(0); arg_mx = mpf(0)
    for t in np.linspace(-0.999999, 0.999999, 4001):
        eta = mpf(float(t)) * pi
        u = (mpf(-1) if eta == 0 else -eta / mp.tan(eta)) + 1j * eta
        q = C / (C + u)
        worst = max(worst, abs(q - mpf(2) / 3) - mpf(2) / 3)
        if abs(im(q)) > mx: mx, arg_mx = abs(im(q)), re(q)
    ok(worst < mpf('1e-20'), 'group4 boundary escapes the inscribed disc by %s' % nstr(worst, 3))
    ok(abs(mx - mpf('0.348609')) < mpf('1e-5'), 'group4 max |Im q| = %s' % nstr(mx, 8))
    # general C on L1: real trace endpoint and A == C on it
    for (a, b) in L1:
        a, b = mpf(a), mpf(b); Cc = a + b
        ok(abs(a * b - Cc) < mpf('1e-30'), 'group4 %s,%s not on L1' % (a, b))
        qsc = Cc / (Cc - 1)
        ok(abs(A_pr(qsc * mpf('0.99'), a, b) - Cc) < mpf('1e-22'), 'group4 A != C just inside q*')
        ok(abs(A_pr(qsc * mpf('1.02'), a, b) - Cc) > mpf('1e-4'), 'group4 A == C just outside q*')
    return ('group 4: D(2,2) real trace = (0,4/3) exactly; boundary inside |q-2/3|<2/3 (slack %s), '
            'max|Im q|=%s at Re q=%s; 4 stays a solution past q* on W_{-1}'
            % (nstr(worst, 3), nstr(mx, 7), nstr(arg_mx, 7)))

# ============================================================ groups 5-6  (monodromy)
def continue_loop(zfun, a, b, center, radius, nsteps, turns=1, k0=0):
    """March q around a circle, at each step pick the W branch nearest the previous value."""
    q0 = mpc(center + radius); w = lambertw(zfun(q0, a, b), k0); k = k0; ks = [k]
    first = w / al(q0)
    for j in range(1, nsteps + 1):
        th = 2 * pi * turns * j / nsteps
        q = mpc(center) + radius * exp(1j * th); z = zfun(q, a, b)
        best = None
        for kk in range(k - 2, k + 3):
            wc = lambertw(z, kk); d = abs(wc - w)
            if best is None or d < best: best, bk, wbest = d, kk, wc
        k, w = bk, wbest; ks.append(k)
    return first, w / al(mpc(center + radius)), k0, k, sorted(set(ks))

def bp_pair(a, b, zk='A'):
    a, b = mpf(a), mpf(b)
    if zk == 'A': s, p = a + b, a * b
    else:         s, p = a * b, mpf(a) ** b
    return [s / (s + lambertw(-s / (mp.e * p), k)) for k in (0, -1)]

def _monodromy_group(zfun, ON, OFF_, tag, locus_star):
    """Loops must avoid q=1 (where alpha=0 and z=0: the apparent/logarithmic point, Rem 4.8),
    so every radius below is taken as a fraction of the distance from the branch point to q=1."""
    rets = 0; swaps = 0; worst_ret = mpf(0)
    for (a, b) in ON:                                   # on the locus: double point, RETURNS
        a, b = mpf(a), mpf(b); qs = locus_star(a, b); gap = qs - 1
        for frac, turns in [(mpf('0.30'), 1), (mpf('0.30'), 2), (mpf('0.70'), 1)]:
            rad = min(mpf('0.25'), frac * gap)
            f, l, _, _, _ = continue_loop(zfun, a, b, qs, rad, 900 * turns, turns)
            ok(abs(f - l) < mpf('1e-12'), '%s on-locus (%s,%s) r=%s did NOT return: %s'
               % (tag, nstr(a, 6), nstr(b, 6), nstr(rad, 4), nstr(abs(f - l), 3)))
            worst_ret = max(worst_ret, abs(f - l)); rets += 1
        ok(abs(mp.diff(lambda t: zfun(t, a, b), qs)) < mpf('1e-12'), '%s dz/dq != 0 on locus' % tag)
    for (a, b) in OFF_:                                 # off the locus: two simple points, SWAP
        a, b = mpf(a), mpf(b); bps = bp_pair(a, b, 'A' if zfun is zA else 'M')
        real = all(abs(im(t)) < mpf('1e-20') for t in bps)
        sep = abs(bps[1] - bps[0])
        for qb in bps:
            ok(abs(mp.diff(lambda t: zfun(t, a, b), qb)) > mpf('1e-6'), '%s dz/dq == 0 off locus' % tag)
            rad = min(mpf('0.06'), mpf('0.40') * abs(qb - 1), mpf('0.40') * sep)
            f, l, k0, k1, _ = continue_loop(zfun, a, b, qb, rad, 1200, 1)
            ok(abs(f - l) > mpf('1e-6') and k1 != k0, '%s off-locus (%s,%s) at %s RETURNED (should swap)'
               % (tag, nstr(a, 6), nstr(b, 6), nstr(qb, 6)))
            # The loop lands exactly on another Lambert sheet over the SAME q: that is the
            # transposition of Thm 4.4.  Which mpmath *label* it carries is cut-dependent
            # (W_{-1}(conj z) = conj(W_1(z)) across (-inf,-1/e]), so test the value, over k != 0.
            q_start = mpc(qb + rad); zst = zfun(q_start, a, b)
            best = min(abs(l - lambertw(zst, kk) / al(q_start)) for kk in (-2, -1, 1, 2))
            ok(best < mpf('1e-20'), '%s off-locus end is on no other W sheet: %s' % (tag, nstr(best, 3)))
            swaps += 1
        # Thm 4.5(3): a loop about BOTH simple points returns (N=2); keep q=1 outside
        if real:
            c = re((bps[0] + bps[1]) / 2); half = sep / 2
            R = (half + (c - 1)) / 2
            ok(half < R < c - 1, '%s cannot separate the pair from q=1 at (%s,%s)' % (tag, a, b))
            f, l, _, _, _ = continue_loop(zfun, a, b, c, R, 2000, 1)
            ok(abs(f - l) < mpf('1e-10'), '%s loop about BOTH at (%s,%s) did not return: %s'
               % (tag, nstr(a, 6), nstr(b, 6), nstr(abs(f - l), 3)))
            rets += 1
    return rets, swaps, worst_ret

def t05_monodromy_A():
    """Thms 4.4, 4.5, Lem 4.3: A-monodromy trivial iff (a,b) in L1."""
    r, s_, w = _monodromy_group(zA, L1[:4], OFF[:4], 'A', lambda a, b: (a + b) / (a + b - 1))
    ok(r >= 12 and s_ >= 8, 'group5 too few loops: %d returns, %d swaps' % (r, s_))
    # Rem 4.5a (referee round 1 fix 5): an admissible Omega for the "loop about both" case exists iff
    # max |z_A + 1/e| < 1/e on [q_0, q_-1].  It does for the four pairs above -- and NOT at (10,10).
    tbl = []
    for (a_, b_, want) in [(2, 3, True), (2, 5, True), (mpf(3)/2, 4, True), (mpf(17)/10, mpf(41)/10, True),
                           (10, 10, False)]:
        a, b = mpf(a_), mpf(b_); bps = sorted([re(t) for t in bp_pair(a, b)])
        mx = max(abs(zA(mpf(float(t)), a, b) + 1 / mp.e)
                 for t in np.linspace(float(bps[0]), float(bps[1]), 600))
        ok((mx < 1 / mp.e) == want, 'group5 Omega-admissibility wrong at (%s,%s): max=%s'
           % (nstr(a, 6), nstr(b, 6), nstr(mx, 8)))
        tbl.append((a_, b_, mx))
    ok(abs(tbl[-1][2] - mpf('1.4715109')) < mpf('1e-6'), 'group5 (10,10) max = %s' % nstr(tbl[-1][2], 10))
    # ... yet the conclusion still holds at (10,10): a rectangle excluding q=1 returns, winding 2
    a = b = mpf(10); bps = sorted([re(t) for t in bp_pair(a, b)])
    ctr = (mpf('1.0015') + mpf('1.35')) / 2; R = (mpf('1.35') - mpf('1.0015')) / 2
    f, l, _, _, _ = continue_loop(zA, a, b, ctr, R, 3000, 1)
    ok(abs(f - l) < mpf('1e-10'), 'group5 (10,10) loop about both did not return: %s' % nstr(abs(f - l), 3))
    ok(ctr - R > 1 and ctr - R < bps[0] and ctr + R > bps[1], 'group5 (10,10) rectangle mis-placed')
    mx = tbl[0][2]
    return ('group 5: A-monodromy -- %d on-locus/enclosing loops RETURN (max |Delta| = %s), '
            '%d off-locus loops SWAP W_0 <-> W_-1; Thm 4.5 Omega admissible at 4 pairs (max %s < 1/e) '
            'and NOT at (10,10) (1.4715 > 1/e), where the loop returns anyway'
            % (r, nstr(w, 3), s_, nstr(mx, 6)))

def t06_monodromy_M():
    """Cor 4.6: M-monodromy trivial iff (a,b) in L2 (a^b = ab)."""
    # every listed pair must actually satisfy a^b = ab (both branches of the FULL locus)
    for (a, b) in L2 + L2_LOW:
        a, b = mpf(a), mpf(b)
        ok(abs(a ** b - a * b) < mpf('1e-20'), 'group6 (%s,%s) not on {a^b=ab}' % (nstr(a, 8), nstr(b, 8)))
        ok(abs((b - 1) * log(a) - log(b)) < mpf('1e-20'), 'group6 R_v != 0 at (%s,%s)' % (nstr(a, 8), nstr(b, 8)))
    # the b<1 witnesses are NOT in characterization.md's narrow L2 = {a^{b-1}=b, b>1}
    for (a, b) in L2_LOW:
        ok(mpf(b) < 1, 'group6 lower-branch witness has b>=1')
    on = [p for p in L2 if abs(mpf(p[0]) ** mpf(p[1]) - mpf(p[0]) * mpf(p[1])) < mpf('1e-25')][:2] + L2_LOW[:2]
    ok(len(on) >= 4, 'group6 needs >= 4 L2 pairs, has %d' % len(on))
    off = [(2, 3), (mpf(3) / 2, 4), (2, 5), (mpf(17) / 10, mpf(41) / 10)]
    r, s_, w = _monodromy_group(zM, on, off, 'M', lambda a, b: (a * b) / (a * b - 1))
    ok(r >= 12 and s_ >= 8, 'group6 too few loops: %d returns, %d swaps' % (r, s_))
    # M(2,2) is identical to A(2,2) since (2,2) in L1 cap L2 (Lem 1.4)
    for q in ['0.3', '0.9', '1.2']:
        ok(abs(M_pr(mpf(q), 2, 2) - A_pr(mpf(q), 2, 2)) < mpf('1e-25'), 'group6 M(2,2) != A(2,2)')
    return ('group 6: M-monodromy -- %d on-L2 loops RETURN (max |Delta| = %s), %d off-L2 loops SWAP; '
            'FULL locus incl. b<1 witnesses (4,1/2) and (%s,0.2) -- outside the narrow L2; M(2,2)==A(2,2)==4'
            % (r, nstr(w, 3), s_, nstr(L2_LOW[1][0], 12)))

# ============================================================ group 7
def Lu(a, b): p = a * b; return p * (p - a - b)
def Rv(a, b): return (b - 1) * log(a) - log(b)
def coeffsA(a, b):
    p, s = a * b, a + b
    c1 = p * (p - s); c2 = c1 * (p - 1) + c1 ** 2 / (2 * p)
    c3 = c2 * (p - 1) + c1 * c2 / p - c1 ** 3 / (3 * p ** 2) + c1 ** 2 / (2 * p)
    return c1, c2, c3
def coeffsM(a, b):
    p = a * b; lam = b * log(a) - log(p)
    d2 = lam * (p - 1) / p; d3 = lam * (2 * (p - 1) ** 2 + lam) / (2 * p ** 2)
    return lam, d2, d3

def t07_corner():
    """Thms 5.3-5.6: Taylor coefficients at r=2; Gamma; the two C^2 points."""
    worst = mpf(0)
    for (a, b) in [(2, 3), (2, 2), (mpf(17)/10, mpf(41)/10), (mpf(6)/5, 6), (mpf(1)/2, 4), (3, mpf(3)/2)]:
        a, b = mpf(a), mpf(b); p = a * b
        c = coeffsA(a, b); d = coeffsM(a, b)
        ok(abs(c[0] - Lu(a, b)) < mpf('1e-30'), 'group7 c1 != L_u')
        ok(abs(d[0] - Rv(a, b)) < mpf('1e-25'), 'group7 d1 != R_v')
        # against the actual germs (IFT solutions of F=0, G=0), by high-order central differences
        fA = lambda e: findroot(lambda y: -e * (y - a - b) + (1 + e) * log(y / p), p + c[0] * e)
        fM = lambda q: findroot(lambda y: (1 - q) * (y - p) + q * (log(y) - b * log(a)), p + d[0] * q)
        # Cauchy/DFT Taylor extraction on a small circle -- also certifies holomorphy (Thm 5.1)
        tA = mp.taylor(fA, mpf(0), 3, method='quad', radius=mpf('0.02'))
        tM = mp.taylor(fM, mpf(0), 3, method='quad', radius=mpf('0.02'))
        ok(abs(tA[0] - p) < mpf('1e-15') and abs(tM[0] - p) < mpf('1e-15'), 'group7 germ value != ab')
        for n, pred, got in [(1, c[0], tA[1]), (2, c[1], tA[2]), (3, c[2], tA[3]),
                             (1, d[0], tM[1]), (2, d[1], tM[2]), (3, d[2], tM[3])]:
            rel = abs(got - pred) / max(mpf(1), abs(pred)); worst = max(worst, rel)
            ok(rel < mpf('1e-12'), 'group7 order-%d coefficient off at (%s,%s): %s vs %s'
               % (n, nstr(a, 5), nstr(b, 5), nstr(got, 14), nstr(pred, 14)))
    # memo cross-check: M''(q) -> 0.4795 at (2,3)
    ok(abs(2 * coeffsM(mpf(2), mpf(3))[1] - mpf('0.4794701208')) < mpf('1e-9'), 'group7 M(2,3)'' != 0.4795')
    # Thm 5.4: Gamma strictly contains {(2,2)}
    E1 = lambda a, b: Lu(a, b) - Rv(a, b)
    ok(abs(E1(mpf(2), mpf(2))) < mpf('1e-30'), 'group7 (2,2) not on Gamma')
    off_pt = findroot(lambda t: E1(mpf(3) / 2, t), mpf('2.86'))
    ok(abs(E1(mpf(3) / 2, off_pt)) < mpf('1e-25') and abs(Lu(mpf(3) / 2, off_pt)) > mpf('0.2'),
       'group7 Gamma point off L1 not found')
    # Thm 5.5: C^2 iff L_u=R_v and lam(2(p-1)^2+lam)=0 -> exactly two points
    E2 = lambda a, b: (b * log(a) - log(a * b)) + 2 * (a * b - 1) ** 2
    r = findroot(lambda x, y: (E1(x, y), E2(x, y)), (mpf('0.36'), mpf('1.30')))
    a2, b2 = r[0], r[1]
    ok(abs(a2 - mpf('0.363248758185884')) < mpf('1e-12'), 'group7 a2 = %s' % nstr(a2, 18))
    ok(abs(b2 - mpf('1.2964448947267')) < mpf('1e-12'), 'group7 b2 = %s' % nstr(b2, 18))
    ok(abs(coeffsM(a2, b2)[2]) < mpf('1e-20'), 'group7 d3 != 0 at (a2,b2)')
    ok(abs(coeffsA(a2, b2)[2] + mpf('0.483947')) < mpf('1e-5'), 'group7 c3 at (a2,b2) = %s'
       % nstr(coeffsA(a2, b2)[2], 12))
    # Thm 5.6: on the branch lam = -2(p-1)^2 with c1 = lam, c3 = 4(p-1)^5(2p+1)/(3p^2), never 0 for p>0
    pp = a2 * b2; vv = pp - 1
    closed = 4 * vv ** 5 * (2 * pp + 1) / (3 * pp ** 2)
    ok(abs(coeffsA(a2, b2)[2] - closed) < mpf('1e-25'), 'group7 c3 closed form off: %s vs %s'
       % (nstr(coeffsA(a2, b2)[2], 15), nstr(closed, 15)))
    for pv in ['0.05', '0.2', '0.5', '0.9', '1.5', '3', '10', '100']:
        pv = mpf(pv)
        ok(abs(4 * (pv - 1) ** 5 * (2 * pv + 1) / (3 * pv ** 2)) > 0 or pv == 1,
           'group7 c3 closed form vanishes at p=%s' % pv)
    # global scan: no other simultaneous solution in (0,60]^2
    G = np.geomspace(1e-3, 60, 700)
    F1 = np.array([[float(Lu(mpf(float(x)), mpf(float(y))) - Rv(mpf(float(x)), mpf(float(y))))
                    for y in G] for x in G])
    F2 = np.array([[float(mpf(float(y)) * log(mpf(float(x))) - log(mpf(float(x)) * mpf(float(y)))
                    + 2 * (mpf(float(x)) * mpf(float(y)) - 1) ** 2) for y in G] for x in G])
    hits = 0
    for i in range(len(G) - 1):
        for j in range(len(G) - 1):
            s1 = F1[i:i+2, j:j+2]; s2 = F2[i:i+2, j:j+2]
            if s1.min() < 0 < s1.max() and s2.min() < 0 < s2.max(): hits += 1
    ok(hits <= 4, 'group7 scan found %d candidate cells (expected the one root)' % hits)
    # Prop 5.6a (referee round 1 bonus): L_u = -2(p-1)^2 is ALGEBRAIC, a quadratic in b.
    def quad(a):
        A2 = 3 * a ** 2 - a; B2 = -(a ** 2 + 4 * a); C2 = mpf(2)
        D = B2 ** 2 - 4 * A2 * C2
        return [] if (A2 == 0 or D < 0) else [(-B2 - sqrt(D)) / (2 * A2), (-B2 + sqrt(D)) / (2 * A2)]
    for a_ in ['0.3', '0.4', '1', '2', '5']:
        a = mpf(a_)
        for bq in quad(a):
            if bq <= 0: continue
            pq, sq = a * bq, a + bq
            ok(abs(3 * pq ** 2 - pq * sq - 4 * pq + 2) < mpf('1e-20'),
               'group7 cubic identity fails at a=%s' % a_)
            ok(abs(pq * (pq - sq) + 2 * (pq - 1) ** 2) < mpf('1e-20'),
               'group7 L_u = -2(p-1)^2 fails at a=%s' % a_)
    ok(abs(a2 * b2 - pp) < mpf('1e-25'), 'group7 p mismatch')
    ok(min(abs(t - b2) for t in quad(a2)) < mpf('1e-15'), 'group7 (a2,b2) not on the algebraic branch')
    # Cor 5.6b: h_- has exactly one sign change on a log-scan; h_+ has none
    hh = lambda a, bq: (bq - 1) * log(a) - log(bq) + 2 * (a * bq - 1) ** 2
    sc = [0, 0]; prev = [None, None]; loc = None
    for x in np.geomspace(1e-8, 1e8, 3001):
        a = mpf(float(x)); bs = quad(a)
        for i in range(2):
            v = hh(a, bs[i]) if (len(bs) == 2 and bs[i] > 0) else None
            if v is not None and prev[i] is not None and prev[i] * v < 0:
                sc[i] += 1
                if i == 0: loc = float(x)
            prev[i] = v
    ok(sc == [1, 0], 'group7 branch sign changes = %s (expected [1,0])' % sc)
    rt = findroot(lambda t: hh(t, quad(t)[0]), mpf(loc))
    ok(abs(rt - a2) < mpf('1e-12'), 'group7 branch root %s != a2' % nstr(rt, 18))
    # (2,2) is C^omega: both germs are the constant 4
    for n in (0, 1, 2): ok(abs(coeffsA(mpf(2), mpf(2))[n]) + abs(coeffsM(mpf(2), mpf(2))[n]) == 0,
                           'group7 (2,2) coefficients not all zero')
    return ('group 7: c1..c3, d1..d3 match the germs (worst rel. %s); Gamma strictly contains {(2,2)}; '
            'C^2 exactly at (2,2) and (%s, %s) [%d scan cells]; there d3=0, c3=%s; '
            'Prop 5.6a: 3p^2-ps-4p+2=0 verified, log-scan gives 1 root on b_- and 0 on b_+'
            % (nstr(worst, 3), nstr(a2, 15), nstr(b2, 15), hits, nstr(coeffsA(a2, b2)[2], 8)))

# ============================================================ group 8
def t08_L1_cap_L2():
    """Thm 5.7 / Rem 5.8: {a+b=ab} cap {a^b=ab} = {(2,2)} in (a,b)-coordinates."""
    g = lambda t: (1 / t - 1) * log(1 + t) + log(t)
    ok(abs(g(mpf(1))) < mpf('1e-28'), 'group8 g(1) != 0')
    for t in ['0.001', '0.05', '0.3', '0.7', '0.95', '0.999']: ok(g(mpf(t)) < 0, 'group8 g>=0 below t=1')
    for t in ['1.001', '1.1', '2', '5', '50', '1000', '1e6']: ok(g(mpf(t)) > 0, 'group8 g<=0 above t=1')
    # scan for any other root
    prev = None; roots = 0
    for t in np.geomspace(1e-4, 1e6, 20000):
        v = g(mpf(float(t)))
        if prev is not None and prev * v < 0: roots += 1
        prev = v
    ok(roots == 1, 'group8 found %d sign changes of g (expected 1)' % roots)
    # direct: the only (a,b) with a+b=ab=a^b
    for a_ in ['1.2', '1.5', '2.5', '3', '5', '10']:
        a = mpf(a_); b = a / (a - 1)
        ok(abs(a + b - a * b) < mpf('1e-25'), 'group8 L1 parametrisation broken')
        ok(abs(a ** b - a * b) > mpf('1e-3'), 'group8 unexpected extra L1 cap L2 point at a=%s' % a_)
    a, b = mpf(2), mpf(2)
    ok(abs(a + b - a * b) < mpf('1e-30') and abs(a ** b - a * b) < mpf('1e-30'), 'group8 (2,2) fails')
    return 'group 8: g has exactly 1 positive zero (t=1); L1 cap L2 = {(2,2)} in (a,b)-coordinates'

# ============================================================ group 9
# Certified count of the C^2 points (complex_rank.md 5.4', Lem 5.6c-5.6e, Prop 5.6f, Thm 5.6g).
# Reduced re-run of scratch/complex_rank_c2_certificate.py: 128 bits (vs 256), depth <= 28 (vs 45),
# 60 bisections (vs 110).  Interval backend: python-flint arb, else mpmath.iv.
try:
    from flint import arb as _arb, fmpq as _fmpq, ctx as _fctx
    _fctx.prec = 128
    def _pt(x):  x = F(x); return _arb(_fmpq(x.numerator, x.denominator))
    def _iv(l, h): return _pt(l).union(_pt(h))
    _ispos = lambda x: x.lower() > 0; _isneg = lambda x: x.upper() < 0
    _lo = lambda x: mpf(x.lower().str(28, radius=False))
    _hi = lambda x: mpf(x.upper().str(28, radius=False))
    _log = lambda x: x.log(); _sqrt = lambda x: x.sqrt(); _num = lambda k: _arb(k)
    _BACKEND = 'python-flint arb, 128 bits'
except ImportError:                                            # pragma: no cover
    from mpmath import iv as _ivmod
    _ivmod.dps = 40
    def _pt(x):  x = F(x); return _ivmod.mpf(x.numerator) / _ivmod.mpf(x.denominator)
    def _iv(l, h): a, b = _pt(l), _pt(h); return _ivmod.mpf([a.a, b.b])
    _ispos = lambda x: x.a > 0; _isneg = lambda x: x.b < 0
    _lo = lambda x: mpf(x.a); _hi = lambda x: mpf(x.b)
    _log = _ivmod.log; _sqrt = _ivmod.sqrt; _num = lambda k: _ivmod.mpf(k)
    _BACKEND = 'mpmath.iv, 40 dps'

def _P(a):  return ((a + 8) * a - 8) * a + 8
def _sD(a): return _sqrt(a * _P(a))
def _bm(a): return _num(4) / (a * a + 4 * a + _sD(a))
def _bp(a): return ((a * a + 4 * a) + _sD(a)) / (2 * a * (3 * a - 1))
def _g(a, b): return (b - 1) * _log(a) - _log(b) + 2 * (a * b - 1) ** 2
def _gm(a): return _g(a, _bm(a))
def _gp(a): return _g(a, _bp(a))
def _dbm(a):
    s = _sD(a); E = a * a + 4 * a + s
    dE = 2 * a + 4 + (_P(a) + a * ((3 * a + 16) * a - 8)) / (2 * s)
    return -_num(4) * dE / (E * E)
def _dgm(a):
    b, bp = _bm(a), _dbm(a)
    return bp * _log(a) + (b - 1) / a - bp / b + 4 * (a * b - 1) * (b + a * bp)

def _certify(f, lo, hi, want, tag, maxdep=28):
    """adaptive bisection: sign(f) == want on [lo,hi]; returns (#leaves, max depth)."""
    stack, leaves, dmax = [(lo, hi, 0)], 0, 0
    while stack:
        l, h, d = stack.pop(); dmax = max(dmax, d)
        try:                                   # a backend that refuses a wide interval (e.g. sqrt of
            v = f(_iv(l, h))                   # a range touching 0) is simply "undecided" -> subdivide
        except (ValueError, ArithmeticError):
            v = None
        if v is not None and ((want > 0 and _ispos(v)) or (want < 0 and _isneg(v))):
            leaves += 1; continue
        ok(d < maxdep, '%s undecided on [%s,%s] at depth %d' % (tag, float(l), float(h), d))
        m = (l + h) / 2; stack.append((l, m, d + 1)); stack.append((m, h, d + 1))
    return leaves, dmax

def t09_c2_certificate():
    """5.4' Thm 5.6g: g_+ > 0 on its domain; g_- has exactly one zero; enclose (a2,b2)."""
    W0, W1 = F(9, 25), F(37, 100)                       # root window [0.36, 0.37]
    # (a) analytic tails (Lem 5.6e) -- spot-check the four proved bounds at their thresholds
    _certify(_gm, F(1, 1000), F(1, 8), -1, '(T1) g_- on [1e-3,1/8]')
    _certify(_gm, F(3), F(1000), +1, '(T2) g_- on [3,1000]')
    _certify(_gp, F(101, 300), F(2, 5), +1, '(T3) g_+ on (1/3,2/5]')
    _certify(_gp, F(6), F(1000), +1, '(T4) g_+ on [6,1000]')
    _certify(lambda a: _P(a) - 6, F(0), F(100), +1, 'P(a) >= 6 (Lem 5.6c(1))')
    # (b) compact middles (Prop 5.6f)
    n1 = _certify(_gp, F(2, 5), F(6), +1, 'g+ on [2/5,6]')
    n2 = _certify(_gm, F(1, 8), W0, -1, 'g- on [1/8,0.36]')
    n3 = _certify(_gm, W1, F(3), +1, 'g- on [0.37,3]')
    # (c) monotonicity certificate + sign change on the window => exactly one root
    ok(_ispos(_dgm(_iv(W0, W1))), "group9 g_-' not certified > 0 on the root window")
    ok(_isneg(_gm(_pt(W0))) and _ispos(_gm(_pt(W1))), 'group9 no certified sign change on window')
    # (d) certified bisection to the enclosure of (a2,b2)
    lo, hi = W0, W1
    for _ in range(60):
        m = (lo + hi) / 2; v = _gm(_pt(m))
        if _isneg(v): lo = m
        elif _ispos(v): hi = m
        else: break
    A2 = _iv(lo, hi); B2 = _bm(A2); P2 = A2 * B2
    a2, b2 = mpf('0.363248758185884206674568137902407'), mpf('1.296444894726698647286682101072311')
    ok(_lo(A2) < a2 < _hi(A2), 'group9 a2 outside its enclosure [%s,%s]' % (_lo(A2), _hi(A2)))
    ok(_lo(B2) < b2 < _hi(B2), 'group9 b2 outside its enclosure [%s,%s]' % (_lo(B2), _hi(B2)))
    ok(_hi(A2) - _lo(A2) < mpf('1e-16'), 'group9 a2 enclosure too wide')
    ok(_lo(P2) < mpf('0.4709319980659026638207337267364') < _hi(P2), 'group9 p2 outside its enclosure')
    # (e) the two alternatives are disjoint: (2,2) is not on the algebraic branch
    Q = lambda a, b: a * (3 * a - 1) * b ** 2 - a * (a + 4) * b + 2
    ok(abs(Q(mpf(2), mpf(2)) - 18) < mpf('1e-25'), 'group9 Q_2(2) != 18')
    ok(abs(Q(a2, b2)) < mpf('1e-28'), 'group9 (a2,b2) not on Q_a(b)=0')
    ok(abs(b2 * log(a2) - log(a2 * b2) + 2 * (a2 * b2 - 1) ** 2) < mpf('1e-28'), 'group9 lambda cond')
    ok(abs(_lo(_bm(_pt(F(1, 3)))) - mpf(18) / 13) < mpf('1e-25'), 'group9 b_-(1/3) != 18/13')
    return ('group 9 [%s]: certified g_+>0 on (1/3,inf) and exactly one zero of g_- ; '
            '%d+%d+%d intervals (max depth %d); a2 in [%s, %s], b2 in [%s, %s]'
            % (_BACKEND, n1[0], n2[0], n3[0], max(n1[1], n2[1], n3[1]),
               nstr(_lo(A2), 22), nstr(_hi(A2), 22), nstr(_lo(B2), 22), nstr(_hi(B2), 22)))

# --------------------------------------------------------------------------- driver
GROUPS = [t01_branch_point_formulas, t02_accumulation_rate, t03_germ_holomorphic_at_zero,
          t04_domain_D22, t05_monodromy_A, t06_monodromy_M, t07_corner, t08_L1_cap_L2,
          t09_c2_certificate]

def main():
    only = sys.argv[1:]; fails = []
    for g in GROUPS:
        if only and not any(o in g.__name__ for o in only): continue
        try:
            print('PASS  %s' % g(), flush=True)
        except Exception as exc:
            fails.append((g.__name__, exc)); print('FAIL  %s: %s' % (g.__name__, exc), flush=True)
    print('\n%d/%d groups passed (theorems/complex_rank.md, card 97c1d019)' % (len(GROUPS) - len(fails), len(GROUPS)))
    return 1 if fails else 0

if __name__ == '__main__':
    sys.exit(main())
