#!/usr/bin/env python
"""Numerical + certified support for theorems/base_monotonicity_round2.md (card b30a65cb).

Groups
  R1a  Lemma 1.6  -- closed form for Q''' vs numerical differentiation of Q''
  R1b  Thm 1.4    -- eps''(s*) = D*/(1+lam) [Q'''(1-lam) + Q''^2(2lam-1)/lam], and = lam^2 D*/(1+lam) at q=1
  R1c  (R1a open) -- scan of the sign of the bracket Q over the window                      [NUMERICAL]
  R2   Thm 2.1    -- Koenigs-free orbit formula D = -v * B_inf vs the harness's D
  R3a  Prop 3.1   -- arb enclosures of D contain the harness's D; radii shrink with n
  R3b  Thm 3.2    -- REDUCED certificate: bracket Q > 0 on [0.05,1] x [1.05,2.71]
  R3c  Thm 3.3    -- REDUCED certificate: D >= c on the whole fundamental domain at one base

Reuses the harness of tests/test_base_monotonicity.py (translation coordinate, adaptive Sigma).
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mpmath import mp, mpf, log, diff
import test_base_monotonicity as B
from test_super_root_path import eq_, ap_, Lq, T
from flint import arb, ctx
import certify_base_monotonicity as C

mp.dps = 30
ctx.prec = C.PREC          # the module fixes 400 bits at import (referee round 1, F4)
OUT = []


def ok(cond, msg):
    if not cond:
        raise AssertionError(msg)


def ab(x):
    return arb(str(x))


def Q3_closed(q, s):
    """Lemma 1.6, evaluated through the arb code path but in mpmath-free form."""
    y = B.ys(q, s)
    Ph = B.Ph(q, y); g = (1 - q) * y + q
    N = (1 - q) * (2 - log(y)) + q / y
    P1 = q * N / g**2
    P2 = q / g**2 * (-g / y**2 - 2 * (1 - q) * N / g)
    m = y * Ph / g
    return m * ((1 + q * Ph / g**2) * P1 + m * P2)


def bases(q, ts):
    lo, hi = eq_(q), ap_(q)
    return [lo + (hi - lo) * mpf(t) for t in ts]


def r1a():
    worst = mpf(0); npts = 0
    for q in ['0.1', '0.5', '0.9', '1']:
        q_ = mpf(q)
        for a in bases(q_, ['0.05', '0.3', '0.75', '0.99']):
            ss = B.sy(q_, Lq(q_, a))
            cf, fd = Q3_closed(q_, ss), diff(lambda z: B.Qpp(q_, z), ss)
            worst = max(worst, abs(cf - fd) / max(abs(fd), mpf('1e-40'))); npts += 1
    ok(worst < mpf('1e-25'), f"Q''' closed form off by {worst}")
    OUT.append(f"  R1a Lemma 1.6: Q''' closed form vs numerical d/ds of Q'': max rel {float(worst):.2e} ({npts} points, 4 q incl. q=1)")


def r1b():
    worst = mpf(0); npts = 0; q1ok = True
    for q in ['0.1', '0.5', '0.9', '1']:
        q_ = mpf(q)
        for a in bases(q_, ['0.55', '0.75', '0.9', '0.99']):
            lm, ss, tau, Ds = B.data(q_, a)
            q2, q3 = B.Qpp(q_, ss), Q3_closed(q_, ss)
            brk = q3 * (1 - lm) + q2**2 * (2 * lm - 1) / lm
            cf = Ds / (1 + lm) * brk
            h = mpf(10)**(-6)
            fd = (B.eps(q_, a, ss + h) - 2 * B.eps(q_, a, ss) + B.eps(q_, a, ss - h)) / h**2
            worst = max(worst, abs(cf - fd) / max(abs(fd), mpf('1e-40'))); npts += 1
            if q_ == 1:
                q1ok = q1ok and abs(brk - lm**2) < mpf('1e-20')
    ok(worst < mpf('1e-8'), f"eps''(s*) closed form off by {worst}")
    ok(q1ok, "at q=1 the bracket is not lam^2")
    OUT.append(f"  R1b Thm 1.4: eps''(s*) closed form vs central 2nd difference: max rel {float(worst):.2e} ({npts} points); at q=1 bracket == lam^2 exactly (Cor. 1.5)")


def r1c():
    worst = None
    for qi in range(1, 11):
        q_ = mpf(qi) / 10
        for ti in range(1, 20):
            a = bases(q_, [mpf(ti) / 20])[0]
            lm, ss, _, _ = B.data(q_, a)
            q2, q3 = B.Qpp(q_, ss), Q3_closed(q_, ss)
            brk = q3 * (1 - lm) + q2**2 * (2 * lm - 1) / lm
            if worst is None or brk < worst[0]:
                worst = (brk, q_, a, lm)
    ok(worst[0] > 0, f"bracket Q went negative: {worst}")
    OUT.append(f"  R1c (R1a, open): bracket Q > 0 at all 190 grid points of the FULL window (both halves); min {float(worst[0]):.3e} at q={float(worst[1])}, lam={float(worst[3]):.2e}  [NUMERICAL]")


def r2():
    def Dorbit(q, a, s, N):
        lm, ss, tau, Ds = B.data(q, a)
        dss = 1 / (1 - lm); dlm = B.Qpp(q, ss) * dss
        si, di, S = s, mpf(0), mpf(0)
        for _ in range(N):
            S += B.Qpp(q, si) * di / B.Qp(q, si)
            di = B.Qp(q, si) * di + 1
            si = B.Q(q, si) + tau
        return -B.v(q, a, s) * (S - (di - dss) / (si - ss) - dlm / (lm * log(lm)))
    worst = mpf(0); npts = 0
    for q in ['0.5', '0.9', '1']:
        q_ = mpf(q)
        for a in bases(q_, ['0.6', '0.85']):
            for h in ['0.3', '1.5']:
                s = B.sy(q_, T(q_, a, mpf(h)))
                lm = B.data(q_, a)[0]
                N = min(400, int(13 * 2.302585 / (-float(log(lm)))) + 5)
                got, ref = Dorbit(q_, a, s, N), B.D(q_, a, s)
                worst = max(worst, abs(got - ref) / abs(ref)); npts += 1
    ok(worst < mpf('1e-10'), f"orbit formula for D off by {worst}")
    OUT.append(f"  R2  Thm 2.1: Koenigs-free D = -v*B_inf (n chosen so lam^n ~ 1e-13) vs the harness's central-difference D: max rel {float(worst):.2e} ({npts} points, both halves, incl. q=1)")


def r3a():
    worst_rad = 0.0; npts = 0; contained = True
    for q in ['0.5', '0.9', '1']:
        q_ = mpf(q)
        for a in bases(q_, ['0.8', '0.9']):
            if a <= 1:
                continue
            L = Lq(q_, a)
            ce = C.Cert(ab(q), ab(L), one=(q_ == 1))
            for h in (['0.4', '1.0'] if q_ == 1 else ['0.0', '0.4', '1.0']):
                y0 = T(q_, a, mpf(h))
                ref = B.D(q_, a, B.sy(q_, y0))
                D30 = ce.enclose(ab(y0), 30)[0]
                D = ce.enclose(ab(y0), 120)[0]
                r = float(ref)
                # the harness's D is a central difference at dps 25-30: good to ~1e-10 rel
                contained = contained and abs(float(D.mid()) - r) <= float(D.rad()) + 1e-9 * abs(r)
                contained = contained and bool(D30.contains(ab(ref)))
                worst_rad = max(worst_rad, float(D.rad())); npts += 1
    ok(contained, "an arb enclosure of D disagreed with the harness value")
    OUT.append(f"  R3a Prop 3.1: arb enclosures of D contain the harness's D at all {npts} points (n=30), and agree with it to 1e-9 at n=120 where the enclosure radius is already <= {worst_rad:.1e} -- the harness's central difference, not the enclosure, is then the limiting error")


def r3b():
    t = time.time()
    good, boxes, worst, depth = C.certify_Qbracket('0.05', '1', '1.05', '2.71', max_depth=26)
    ok(good, f"reduced bracket certificate failed: {worst}")
    OUT.append(f"  R3b Thm 3.2 (reduced): bracket Q > 0 CERTIFIED on q in [0.05,1] x L in [1.05,2.71]: {boxes} boxes, depth {depth}, min box bound {float(worst):.2e}, {time.time()-t:.1f}s")


def r3c():
    t = time.time()
    good, boxes, worst, depth = C.certify_orbit(arb('0.5'), arb('1.6'), 0.7, max_depth=20, digits=9)
    ok(good, f"reduced orbit certificate (deformed) failed: {worst}")
    OUT.append(f"  R3c Thm 3.3 (reduced): D >= 0.7 CERTIFIED on the whole fundamental domain y in [1,a] at q=0.5, L=1.6 (a=1.1521353, lam=0.796155): {boxes} boxes, depth {depth}, certified min D >= {float(worst):.5f}, {time.time()-t:.1f}s -- so d_a T_q(a,h) > 0 for EVERY real h > 0 at that base (q<1: the fundamental domain starts at y=1=T_q(a,0), where Prop 2.6's integral is anchored)")
    t = time.time()
    good, boxes, worst, depth = C.certify_orbit(arb(1), arb(2), 0.7, one=True, max_depth=20, digits=9, y_start='1.05')
    ok(good, f"reduced orbit certificate (classical) failed: {worst}")
    OUT.append(f"  R3d Thm 3.4 (reduced): D >= 0.7 CERTIFIED on [1.05, a^1.05] at q=1, a=sqrt(2) (L=2, lam=ln2): {boxes} boxes, depth {depth}, certified min D >= {float(worst):.5f}, {time.time()-t:.1f}s -- a statement about D on the sub-orbit y in [1.05,L) ONLY; base-monotonicity at q=1 is Cor 3.5 and is CONDITIONAL on D >= 0 over y in (1,1.05], since Prop 2.6 of super_root_path.md anchors R(h) = int_0^h D*E at y = 1 (referee round 1, must-fix 1)")


if __name__ == '__main__':
    print(f"test_base_monotonicity_round2.py  (card b30a65cb, theorems/base_monotonicity_round2.md), dps={mp.dps}, arb prec={ctx.prec}")
    seen = 0
    for f in (r1a, r1b, r1c, r2, r3a, r3b, r3c):
        f()
        while seen < len(OUT):
            print(OUT[seen], flush=True); seen += 1
    print("ALL PASS")
