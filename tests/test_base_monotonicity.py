#!/usr/bin/env python
"""Numerical support for theorems/base_monotonicity.md (card e6778c2d).

Route (1) of super_root_path.md (O1): in s = ln Phi_q(y), tau = ln Phi_q(a) the base family
f_{q,a} becomes the TRANSLATION family H_tau = Q + tau with Q = ln o Phi_q^{-1} o exp fixed
(Q = exp at q=1).  Then d_tau H = 1 and d_tau H' = 0, so the two-term propagation identity of
super_root_path.md Thm. 2.8 collapses to the one-term  D(H(s)) = Q'(s) D(s) - v'(H(s)).

Groups: 1 coordinates and Q closed forms | 2 the two transport identities | 3 Thm 2.6
(v' < ln lam on the upper-half orbit, and its failure on the lower half) | 4 Lemma 3.1
fixed-point constants | 5 Thm 3.3 exact renormalised representation | 6 margin scan of the
missing inequality (Thm 4.2) | 7 D > 0 on the forward orbit + R(h) > 0 spot checks | 8 Prop 2.8: the Abel-coordinate
criterion and monotone dependence of alpha_a, psi_a on a.

Reuses the Koenigs harness of tests/test_third_strip.py via tests/test_super_root_path.py.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mpmath import mp, mpf, log, exp, diff, re as RE, e as E
from test_super_root_path import K, V, T, eq_, ap_, Ph, Phinv, fq, Lq

mp.dps = 25
QS = [mpf('0.5'), mpf('0.9'), mpf(1)]
FD = mpf(10) ** (-8)                       # finite-difference step in tau


def ok(cond, msg):
    if not cond: raise AssertionError(msg)

def dPh(q, x):  return 1 / x if q == 1 else (1 - q) + q / x
def fp(q, a, y):                                   # f'_{q,a}(y), exact
    return log(a) * a ** y if q == 1 else Ph(q, a) / dPh(q, fq(q, a, y))
def psi2(q, a, y):
    """(psi(y), psi'(y)) in one pass: psi = ser(g^n y - L)/lam^n, chain rule for psi'."""
    k = K(q, a); z, n, dpr = y, 0, mpf(1)
    while abs(z - k.L) > k.tol and n < 4000:
        dpr *= fp(q, a, z); z = k.g(z); n += 1
    x = z - k.L
    S = sum(k.c[i] * x ** i for i in range(1, k.N + 1))
    Sp = sum(i * k.c[i] * x ** (i - 1) for i in range(1, k.N + 1))
    return S / k.lm ** n, Sp * dpr / k.lm ** n
def sy(q, y):   return RE(log(Ph(q, y)))                       # s = ln Phi_q(y)
def ys(q, s):   return RE(Phinv(q, exp(s)))                    # inverse
def Q(q, s):    return RE(log(Phinv(q, exp(s))))               # Q = ln o Phi^{-1} o exp
def Qp(q, s):   y = ys(q, s); return Ph(q, y) / (y * dPh(q, y))
def Qpp(q, s):
    y = ys(q, s)
    num = q * ((1 - q) * (2 - log(y)) + q / y)
    return Ph(q, y) / dPh(q, y) * num / (y ** 2 * dPh(q, y) ** 2)
def v(q, a, s):
    y = ys(q, s); k = K(q, a); ps, dps = psi2(q, a, y)
    return RE(log(k.lm) * ps / dps) * dPh(q, y) / Ph(q, y)
def vp(q, a, s): return RE(diff(lambda z: v(q, a, z), s))
def D(q, a, s):                                   # d_tau v_tau(s), fixed s
    t = sy(q, a)
    return (v(q, ys(q, t + FD), s) - v(q, ys(q, t - FD), s)) / (2 * FD)

def orbit_s(q, a, hs):    return [sy(q, T(q, a, h)) for h in hs]
def data(q, a):
    lm = RE(K(q, a).lm)
    return lm, sy(q, Lq(q, a)), sy(q, a), -log(lm) / (1 - lm)     # lam, s*, tau, D*

def Xi_inf(q, a):
    lm, ss, _, _ = data(q, a)
    return Qpp(q, ss) * (1 - lm + log(lm)) / (lm * (1 - lm) ** 2 * log(lm))
def eps(q, a, s):
    lm, ss, tau, Ds = data(q, a)
    return Ds * (Qp(q, s) - 1) - vp(q, a, Q(q, s) + tau)
def Sigma(q, a, s):
    """Terms decay like lam^k, so a FIXED term count is wrong near a_+(q) (referee round 1:
    N=45 leaves a ~3% one-signed tail at lam=0.93 and biases every upper-half margin up).
    Stop instead when the term is below the working precision OR when it stops decreasing --
    the latter is the noise floor, reached because eps has a double zero at s* while v_k does
    not, so eps/v_k eventually amplifies roundoff by lam^{-k}."""
    lm, ss, tau, Ds = data(q, a)
    tot, th, prev = mpf(0), s, None
    stop = mpf(10) ** (-mp.dps + 2)
    for _ in range(4000):
        nxt = Q(q, th) + tau; vk = v(q, a, nxt)
        if vk == 0: break
        t_ = eps(q, a, th) / vk
        if prev is not None and abs(t_) >= abs(prev): break        # noise floor
        tot += t_; th = nxt; prev = t_
        if abs(t_) < stop: break
    return tot
def D_rep(q, a, s):                                # Thm 3.3
    _, _, _, Ds = data(q, a)
    return Ds + v(q, a, s) * (Xi_inf(q, a) - Sigma(q, a, s))

def bases(q, fracs):
    lo, hi = eq_(q), ap_(q)
    return [lo + (hi - lo) * mpf(t) for t in fracs]
def hgrid(q, n=6):                                  # orbit heights; q=1 must avoid y=1 (s=-oo)
    lo = mpf('0.35') if q == 1 else mpf(0)
    return [lo + (mpf(6) - lo) * mpf(i) / (n - 1) for i in range(n)]


# --------------------------------------------------------------------- groups
def t1_coordinates():
    """Prop 2.2 / Lemma 2.3: H_tau = Q + tau, s_0 = ln(1-q), Q = exp at q=1, Q' Q'' forms."""
    n = 0
    for q in QS:
        for a in bases(q, ['0.15', '0.5', '0.9']):
            tau = sy(q, a)
            for h in hgrid(q, 4):
                s = sy(q, T(q, a, h))
                ok(abs(sy(q, fq(q, a, ys(q, s))) - (Q(q, s) + tau)) < mpf(10) ** (-20),
                   "H_tau(s) = Q(s) + tau")
                ok(abs(Qp(q, s) - RE(diff(lambda z: Q(q, z), s))) < mpf(10) ** (-18),
                   "Q' closed form")
                ok(abs(Qpp(q, s) - RE(diff(lambda z: Q(q, z), s, 2))) < mpf(10) ** (-14),
                   "Q'' closed form")
                ok(Qpp(q, s) > 0, "Q'' > 0 on the forward orbit")
                if q == 1: ok(abs(Q(q, s) - exp(s)) < mpf(10) ** (-20), "Q = exp at q=1")
                n += 1
        if q < 1: ok(abs(sy(q, mpf(1)) - log(1 - q)) < mpf(10) ** (-22), "s_0 = ln(1-q)")
    print("  1  Prop 2.2 / Lemma 2.3: H_tau = Q+tau, Q'=Phi/(yPhi'), Q''>0 closed form, "
          "Q=exp at q=1  (%d points, 3 q x 3 a)" % n)


def t2_transport():
    """Thm 2.5: D(H(s)) = Q'(s)D(s) - v'(H(s))  and  v'(H(s)) = v'(s) + (Q''/Q')v(s)."""
    worst1 = worst2 = mpf(0); n = 0
    for q in QS:
        for a in bases(q, ['0.2', '0.6', '0.9']):
            tau = sy(q, a)
            for h in hgrid(q, 3):
                s = sy(q, T(q, a, h)); Hs = Q(q, s) + tau
                r1 = abs(D(q, a, Hs) - (Qp(q, s) * D(q, a, s) - vp(q, a, Hs)))
                r2 = abs(vp(q, a, Hs) - (vp(q, a, s) + Qpp(q, s) / Qp(q, s) * v(q, a, s)))
                worst1, worst2, n = max(worst1, r1), max(worst2, r2), n + 1
    ok(worst1 < mpf(10) ** (-6), "(2.1) transport identity")     # D is a finite difference
    ok(worst2 < mpf(10) ** (-14), "(2.2) v' identity")
    print("  2  Thm 2.5 at 25 dps: (2.1) one-term transport max resid %s (limited by the "
          "working precision, not by the difference quotient -- see group 2b); (2.2) v' "
          "identity max resid %s  (%d points)"
          % (mp.nstr(worst1, 3), mp.nstr(worst2, 3), n))


def t2b_high_precision():
    """Referee round 1: at 25 dps the working precision, not the difference quotient, is the
    bottleneck.  Re-run (2.1), (2.2) and Thm 3.3 at 45 dps, and check that the central
    difference for D is stable across four step sizes."""
    global FD
    from test_super_root_path import _KC
    dps0, fd0 = mp.dps, FD
    mp.dps, FD = 45, mpf(10) ** (-14); _KC.clear()
    try:
        rows = []
        for (qs, as_) in [('0.5', '0.879639'), ('0.5', '1.12964'), ('1', '1.4002')]:
            q, a = mpf(qs), mpf(as_)
            lm, ss, tau, Ds = data(q, a); s_ = sy(q, T(q, a, mpf('0.5'))); Hs = Q(q, s_) + tau
            r1 = abs(D(q, a, Hs) - (Qp(q, s_) * D(q, a, s_) - vp(q, a, Hs)))
            r2 = abs(vp(q, a, Hs) - (vp(q, a, s_) + Qpp(q, s_) / Qp(q, s_) * v(q, a, s_)))
            r3 = abs(D_rep(q, a, s_) - D(q, a, s_)) / abs(D(q, a, s_))
            rows.append((q, a, lm, r1, r2, r3))
            ok(r1 < mpf(10) ** (-28) and r2 < mpf(10) ** (-40) and r3 < mpf(10) ** (-18),
               "45-dps residuals at q=%s a=%s" % (qs, as_))
        q, a = mpf('0.5'), mpf('1.12964'); s_ = sy(q, T(q, a, mpf('0.5')))
        vals = []
        for e in (6, 8, 10, 14):
            FD = mpf(10) ** (-e); vals.append(D(q, a, s_))
        spread = max(abs(x - vals[-1]) for x in vals) / abs(vals[-1])
        ok(spread < mpf(10) ** (-13), "central difference stable across steps")
    finally:
        mp.dps, FD = dps0, fd0; _KC.clear()
    print("  2b at 45 dps: (2.1) resid <= %s, (2.2) <= %s, Thm 3.3 rel <= %s (3 points); the "
          "central difference for D agrees to rel. %s across steps 1e-6..1e-14, so it is NOT "
          "the bottleneck"
          % (mp.nstr(max(r[3] for r in rows), 3), mp.nstr(max(r[4] for r in rows), 3),
             mp.nstr(max(r[5] for r in rows), 3), mp.nstr(spread, 3)))


def t3_vprime():
    """Thm 2.6: v' < ln lam on the orbit for a>1; v' > ln lam (and often >0) for a<1."""
    hi_worst, lo_worst, pos = mpf(0), mpf(0), []
    for q in QS:
        for a in bases(q, ['0.02', '0.2', '0.5', '0.8', '0.97']):
            lm, ss, tau, Ds = data(q, a)
            for h in hgrid(q, 5):
                s = sy(q, T(q, a, h))
                if abs(s - ss) < mpf(10) ** (-6): continue
                d = vp(q, a, s) - log(lm)
                if a > 1:
                    ok(d < 0, "v' < ln lam on the upper-half orbit (q=%s a=%s)"
                       % (mp.nstr(q, 3), mp.nstr(a, 5)))
                    hi_worst = min(hi_worst, d)
                else:
                    ok(d > 0, "v' > ln lam on the lower-half orbit")
                    lo_worst = max(lo_worst, d)
                    if vp(q, a, s) > 0: pos.append((q, a))
    print("  3  Thm 2.6: a>1 half v'-ln(lam) < 0 everywhere (max %s); a<1 half v'-ln(lam) > 0 "
          "everywhere (max %s), with v' itself POSITIVE at %d sampled points -- the "
          "propagation criterion is genuinely one-sided"
          % (mp.nstr(hi_worst, 3), mp.nstr(lo_worst, 3), len(pos)))


def t4_fixed_point_constants():
    """Lemma 3.1: D(s*) = D*, v''(s*) = Q''(s*)D*/lam, D'(s*) closed form."""
    w1 = w2 = w3 = mpf(0); n = 0
    for q in QS:
        for a in bases(q, ['0.1', '0.4', '0.7', '0.95']):
            lm, ss, tau, Ds = data(q, a)
            w1 = max(w1, abs(D(q, a, ss) - Ds) / Ds)
            vpp = RE(diff(lambda z: v(q, a, z), ss, 2))
            w2 = max(w2, abs(vpp - Qpp(q, ss) * Ds / lm) / abs(vpp))
            fml = Qpp(q, ss) * (1 - lm + log(lm)) / (lm * (1 - lm) ** 2)
            num = RE(diff(lambda z: D(q, a, z), ss))
            w3 = max(w3, abs(num - fml) / abs(fml))
            ok(fml < 0, "D'(s*) < 0")
            n += 1
    ok(w1 < mpf(10) ** (-6) and w2 < mpf(10) ** (-8) and w3 < mpf(10) ** (-5),
       "Lemma 3.1 constants")
    print("  4  Lemma 3.1: rel. errors  D(s*)=D* %s | v''(s*)=Q''(s*)D*/lam %s | "
          "D'(s*) closed form %s, and D'(s*)<0 in all %d cases"
          % (mp.nstr(w1, 3), mp.nstr(w2, 3), mp.nstr(w3, 3), n))


def t5_representation():
    """Thm 3.3: D(s) = D* + v(s)(Xi_inf - Sigma(s)) against a finite-difference D."""
    worst = mpf(0); n = 0
    for q in QS:
        for a in bases(q, ['0.1', '0.35', '0.6', '0.85']):
            lm, ss, tau, Ds = data(q, a)
            for h in hgrid(q, 3):
                s = sy(q, T(q, a, h))
                if abs(s - ss) < mpf(10) ** (-6): continue
                r = abs(D_rep(q, a, s) - D(q, a, s)) / abs(D(q, a, s))
                worst = max(worst, r); n += 1
    ok(worst < mpf(10) ** (-9), "Thm 3.3 representation")
    print("  5  Thm 3.3 exact representation vs central-difference D: max rel. error %s "
          "(%d points, 3 q x 4 a, both halves; adaptive Sigma -- the old fixed 45-term "
          "truncation, not the difference quotient, was the 1e-8 bottleneck)"
          % (mp.nstr(worst, 3), n))


def _scan(q, a, hs):
    """min over the orbit heights of D, of the normalised ratio, and of eps (upper half).
    Xi is taken as (D - D*)/v -- no series truncation (referee round 1)."""
    lm, ss, tau, Ds = data(q, a); Xi0 = Xi_inf(q, a)
    mD = mr = me = None
    for h in hs:
        s_ = sy(q, T(q, a, mpf(h)))
        if abs(s_ - ss) < mpf(10) ** (-9): continue
        d = D(q, a, s_); Xi = (d - Ds) / v(q, a, s_)
        r = Xi / Xi0 if a > 1 else d / Ds
        mD = d if mD is None else min(mD, d)
        mr = r if mr is None else min(mr, r)
        if a > 1:
            e_ = eps(q, a, s_); me = e_ if me is None else min(me, e_)
        ok(d > 0, "D > 0 on the forward orbit (q=%s a=%s h=%s)"
           % (mp.nstr(q, 3), mp.nstr(a, 6), h))
    return mD, mr, me


def t6_margin_scan():
    """Thm 4.2 / (M): the invariant quantity is D itself.  The normalised ratios
    Xi/Xi_inf (upper) and D/D* (lower) are reported too, but they degenerate at the window
    ends for normalisation reasons only -- see group 6b."""
    HS = ['0', '0.05', '0.25', '0.5', '1', '2', '4', '8']
    print("      q    a         lam      half   min D      ratio (up Xi/Xi_inf | lo D/D*)")
    gD, gr = {}, {'up': None, 'lo': None}; gmin = None; eps_min = None
    for q in QS:
        for a in bases(q, ['0.01', '0.1', '0.3', '0.5', '0.7', '0.9', '0.99']):
            hs = [h for h in HS if not (q == 1 and h == '0')]
            mD, mr, me = _scan(q, a, hs)
            if mD is None: continue
            half = 'up' if a > 1 else 'lo'
            gr[half] = mr if gr[half] is None else min(gr[half], mr)
            gmin = mD if gmin is None else min(gmin, mD)
            if me is not None: eps_min = me if eps_min is None else min(eps_min, me)
            print("      %-4s %-9s %-8s %-6s %-10s %s" % (mp.nstr(q, 3), mp.nstr(a, 6),
                  mp.nstr(RE(K(q, a).lm), 4), half, mp.nstr(mD, 6), mp.nstr(mr, 5)))
    # independent cross-check: the Sigma series reproduces Xi = (D - D*)/v
    worst = mpf(0)
    for q in QS:
        a = bases(q, ['0.6'])[0]; lm, ss, tau, Ds = data(q, a)
        s_ = sy(q, T(q, a, mpf('0.5')))
        worst = max(worst, abs((Xi_inf(q, a) - Sigma(q, a, s_)) - (D(q, a, s_) - Ds)
                               / v(q, a, s_)))
    ok(worst < mpf(10) ** (-9), "Sigma cross-check")
    print("  6  (M): min D over the in-window scan %s (D > 0 at every point); worst ratio "
          "upper %s, lower %s; min eps on the upper half %s (>=0 is open point (B3)); "
          "Xi_inf - Sigma vs (D-D*)/v agree to %s"
          % (mp.nstr(gmin, 5), mp.nstr(gr['up'], 5), mp.nstr(gr['lo'], 5),
             mp.nstr(eps_min, 4), mp.nstr(worst, 3)))


def t6b_window_ends():
    """Referee round 1: the reported 'worst margins' were an artefact of stopping the scan
    at t in [0.01, 0.99].  Push to t = 1e-6 and t = 1 - 1e-5.  Both ratios fall towards 0
    there (Xi_inf ~ Q''(s*)/(2(1-lam)) and D* = -ln lam/(1-lam) diverge), but min D does not."""
    HS = ['0', '0.05', '0.25', '0.5', '1', '2', '4', '8']
    print("      q    t        a           lam         min D      ratio")
    gmin, rmin = None, None
    for qs in ['0.5', '0.9', '1', '0.1']:
        q = mpf(qs)
        for ts in ['1e-6', '0.99999']:
            lo, hi = eq_(q), ap_(q); a = lo + (hi - lo) * mpf(ts)
            hs = [h for h in HS if not (q == 1 and h == '0')]
            mD, mr, _ = _scan(q, a, hs)
            if mD is None: continue
            gmin = mD if gmin is None else min(gmin, mD)
            rmin = mr if rmin is None else min(rmin, mr)
            print("      %-4s %-8s %-11s %-11s %-10s %s" % (qs, ts, mp.nstr(a, 8),
                  mp.nstr(RE(K(q, a).lm), 5), mp.nstr(mD, 6), mp.nstr(mr, 4)))
    ok(gmin > mpf('0.5'), "min D stays well away from 0 at the window ends")
    print("  6b window ends (t = 1e-6, 1-1e-5, 4 values of q): min D = %s -- bounded away "
          "from 0 -- while the normalised ratio falls to %s.  The ratios degenerate, the "
          "invariant D does not." % (mp.nstr(gmin, 6), mp.nstr(rmin, 4)))


def t7_monotonicity():
    """The conclusion itself: D>0 on the orbit and R(h)=d_a T > 0 for h in (0,1)."""
    dmin, rmin, n = None, None, 0
    for q in QS:
        for a in bases(q, ['0.05', '0.35', '0.65', '0.95']):
            for h in hgrid(q, 4):
                s = sy(q, T(q, a, h)); d = D(q, a, s)
                ok(d > 0, "D > 0 on the forward orbit")
                dmin = d if dmin is None else min(dmin, d)
            da = a * mpf(10) ** (-6)
            for hs in ['0.15', '0.4', '0.75', '1']:
                h = mpf(hs)
                r = (T(q, a + da, h) - T(q, a - da, h)) / (2 * da)
                ok(r > 0, "R(h) > 0")
                rmin = r if rmin is None else min(rmin, r); n += 1
    print("  7  D > 0 at every sampled forward-orbit point (min %s); R(h)=d_a T_q(a,h) > 0 "
          "at %d (q,a,h) with h in (0,1] (min %s)"
          % (mp.nstr(dmin, 5), n, mp.nstr(rmin, 5)))


def t8_abel_dependence():
    """Prop 2.8 third box: R(h) = V_a(T)[d_a alpha_a(1) - d_a alpha_a(T)].  The equivalence
    in Prop 2.8(1) is that d_a alpha_a stays on one side of its value at y=1; what is checked
    here in addition is the STRONGER strict monotonicity along the orbit (decreasing for a>1,
    increasing for a<1), which is the D > 0 reading -- sufficient, not necessary (referee
    round 1: the file previously asserted the monotone form as the equivalence)."""
    def psia(q, a, y):   return psi2(q, a, y)[0]
    def Va(q, a, y):
        ps, dps = psi2(q, a, y); return RE(log(K(q, a).lm) * ps / dps)
    def alpha(q, a, y):  return log(abs(psia(q, a, y))) / log(RE(K(q, a).lm))
    def dpar(fn, q, a, y):
        da = a * mpf(10) ** (-7)
        return (fn(q, a + da, y) - fn(q, a - da, y)) / (2 * da)
    worst, npts, nps, mono = mpf(0), 0, 0, 0
    for q in QS:
        cand = [a for a in bases(q, ['0.20', '0.32', '0.45', '0.58', '0.72', '0.86', '0.95'])
                if mpf('0.12') < RE(K(q, a).lm) < mpf('0.93')]
        ok(len(cand) >= 5, "at least 5 usable bases per q in group 8")
        for a in cand:
            A1 = dpar(alpha, q, a, mpf(1))         # T_q(a,0) = 1 for every base
            prev = None
            hs = [mpf(t) for t in ('0.25', '0.75', '1.5', '2.5', '3.5')]
            for h in hs:
                y = T(q, a, h)
                if abs(y - Lq(q, a)) < mpf(10) ** (-12): continue
                Ay = dpar(alpha, q, a, y)
                if dpar(psia, q, a, y) != 0: nps += 1
                da = a * mpf(10) ** (-6)
                R = (T(q, a + da, h) - T(q, a - da, h)) / (2 * da)
                pred = Va(q, a, y) * (A1 - Ay)
                worst = max(worst, abs(pred - R) / max(abs(R), mpf(1)))
                if prev is not None:
                    ok((Ay < prev) if a > 1 else (Ay > prev),
                       "d_a alpha_a monotone along the forward orbit (q=%s a=%s)"
                       % (mp.nstr(q, 3), mp.nstr(a, 5)))
                    mono += 1
                prev = Ay; npts += 1
    ok(worst < mpf(10) ** (-6), "Prop 2.8 identity")
    print("  8  Prop 2.8: R(h) = V(T)[d_a alpha(1) - d_a alpha(T)] to max rel. error %s at %d "
          "points (3 q x >=5 a with 0.12<lam<0.93, both halves; d_a alpha is ill-conditioned "
          "outside that range); the STRONGER strict monotonicity of d_a alpha_a along the "
          "orbit holds in all %d consecutive pairs; d_a psi_a nonzero at %d points"
          % (mp.nstr(worst, 3), npts, mono, nps))


if __name__ == '__main__':
    print("test_base_monotonicity.py  (card e6778c2d, theorems/base_monotonicity.md), dps=%d"
          % mp.dps)
    for g in [t1_coordinates, t2_transport, t2b_high_precision, t3_vprime, t4_fixed_point_constants,
              t5_representation, t6_margin_scan, t6b_window_ends, t7_monotonicity,
              t8_abel_dependence]:
        g()
    print("ALL GROUPS PASSED (10 groups)")
