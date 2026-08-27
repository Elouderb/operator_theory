#!/usr/bin/env python
"""Support for theorems/base_monotonicity_region.md (card d67cee32).

Groups
  G1  §1     -- the (q,L) parametrisation: s* = ln Phi_q(L) (NOT ln Phi_q(a)), lambda = Q'(s*),
                Phi_q(L) = L Phi_q(a), the orbit-step identity d_{k+1} = Delta_k Phi_q(a),
                and the two closed cancellation-free forms of §2.2(a)
  G2  §2     -- Taylor-model SOUNDNESS: the box enclosure of D contains the round-2 certifier's
                thin enclosure at interior points of the box (and reproduces it exactly at eta=0)
  G3  §3     -- the parameter-dependent fundamental domain: a_hi >= sup_box a(q,L) and a_hi < inf_box L
  G4  §2.4   -- MEASURED eta-scaling, side by side with the round-2 certifier (round 2 §3.4(i)
                protocol: q=0.7, L=1.5, y0=[1.05,1.0501], digits=9)
  G5  §4     -- REDUCED region certificate (a small rectangle, one process)
  G6  §4     -- cross-check against round 2 Thm 3.3's point certificates inside the region

Run:  .venv/bin/python tests/test_base_monotonicity_region.py
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb, ctx
import certify_base_monotonicity as C
import certify_base_monotonicity_region as R

ctx.prec = R.PREC
OUT = []


def ok(cond, msg):
    if not cond:
        raise AssertionError(msg)


def contains(outer, inner):
    """outer (a ball) contains the ball inner."""
    return (float((arb(inner.lower()) - arb(outer.lower())).lower()) >= 0 and
            float((arb(outer.upper()) - arb(inner.upper())).lower()) >= 0)


def g1():
    worst_fix, worst_lam, worst_step = 0.0, 0.0, 0.0
    npts = 0
    for q in ['0.3', '0.5', '0.7', '0.9', '0.96']:
        for L in ['1.02', '1.2', '1.5', '1.85']:
            q_, L_ = arb(q), arb(L)
            PhL = C.PHI(q_, L_)
            lam = PhL / ((1 - q_) * L_ + q_)
            a = C.PHIinv(q_, PhL / L_)
            # (i) the fixed point in the s-chart is s* = ln Phi_q(L), i.e. Q(s*) + tau = s*
            s_star = PhL.log()
            tau = C.PHI(q_, a).log()
            worst_fix = max(worst_fix, abs(float(a.log() * 0 + (L_.log() + tau - s_star))))
            # (ii) lambda = Q'(s*) = Phi/g at y = L
            worst_lam = max(worst_lam, abs(float(lam - C.Qderivs(q_, L_)[0])))
            # (iii) the orbit step identity d_{k+1} = Delta_k Phi_q(a), and the two closed forms
            Pha = PhL / L_
            y = arb(1) + (a - 1) * arb('0.37')            # a point of the fundamental domain
            ynew = C.PHIinv(q_, y * Pha)
            worst_step = max(worst_step, abs(float(
                (C.PHI(q_, ynew) - PhL) - (y - L_) * Pha)))
            # p - lambda, cancellation-free closed form (§2.2(a))
            Dl, gL, gk = ynew - L_, (1 - q_) * L_ + q_, (1 - q_) * ynew + q_
            pml_closed = q_ * ((1 - q_) * (1 - L_.log()) * Dl + gL * (1 + Dl / L_).log()) / (gk * gL)
            ok(abs(float(C.Qderivs(q_, ynew)[0] - lam - pml_closed)) < 1e-30,
               f"closed form for Q'(s_k)-lambda failed at q={q}, L={L}")
            # (Q'(s_k)-lambda)/u_k in the Delta-cancelled form
            u = ((1 + (C.PHI(q_, ynew) - PhL) / PhL)).log()
            x = Dl / L_
            t = (1 + x).log() / x
            pi = (1 - q_) + q_ * t / L_
            z = Dl * pi / PhL
            sig = (1 + z).log() / z
            NL = (1 - q_) * (2 - L_.log()) + q_ / L_
            phat = q_ * (NL + gL * x * ((t - 1) / x) / L_) / (gk * gL)
            ok(abs(float(pml_closed / u - phat * PhL / (pi * sig))) < 1e-28,
               f"Delta-cancelled form of (Q'-lam)/u failed at q={q}, L={L}")
            npts += 1
    ok(worst_fix < 1e-30 and worst_lam < 1e-30 and worst_step < 1e-28,
       f"parametrisation identities: {worst_fix}, {worst_lam}, {worst_step}")
    OUT.append(f"  G1 §1: s* = ln Phi_q(L) with Q(s*)+tau = s* (max |resid| {worst_fix:.1e}), "
               f"lambda = Q'(s*) ({worst_lam:.1e}), orbit step d' = Delta*Phi_q(a) ({worst_step:.1e}), "
               f"and BOTH closed cancellation-free forms of §2.2(a) verified at {npts} (q,L) points "
               f"-- tau = ln Phi_q(a) = s* - ln L is NOT the fixed point")


def g2():
    worst_thin, checks = 0.0, 0
    for (q, L, y0, dg) in [('0.5', '1.6', '1.05', 10), ('0.9', '1.2', '1.1', 10),
                           ('0.3', '1.8', '1.05', 8), ('0.7', '1.3', '1.12', 10)]:
        ce, n, ahi, _ = R.box_data(q, q, L, L, digits=dg)
        tm = ce.enclose(R.TMvar(arb(y0), 2), n)
        old = C.Cert(arb(q), arb(L)).enclose(arb(y0), n)[0]
        ok(float(arb.intersection(tm, old).rad()) >= 0, "thin TM and round-2 enclosures disjoint")
        worst_thin = max(worst_thin, abs(float(tm.mid() - old.mid())))
        checks += 1
    # box soundness: the Taylor-model enclosure over a box contains the exact D at interior points
    eta, ey = arb('1e-3'), arb('4e-3')
    qc, Lc, yc = arb('0.5'), arb('1.6'), arb('1.08')
    ce, n, ahi, ee = R.box_data(qc - eta, qc + eta, Lc - eta, Lc + eta, digits=10)
    R.set_box((ee[0], ee[1], arb(ey.upper())))
    box = ce.enclose(R.TMvar(yc, 2), n)
    inside = 0
    for (dq, dL, dy) in [(0, 0, 0), (1, 1, 1), (-1, -1, -1), (1, -1, 1), (-1, 1, -1),
                         ('0.37', '-0.82', '0.61')]:
        qq, LL = qc + eta * arb(dq), Lc + eta * arb(dL)
        yy = yc + ey * arb(dy)
        pt = C.Cert(qq, LL).enclose(yy, n)[0]
        ok(contains(box, pt), f"TM box enclosure misses the exact D at ({dq},{dL},{dy}): "
                              f"box={box.str(8)} pt={pt.str(8)}")
        inside += 1
    OUT.append(f"  G2 §2: TM reproduces the round-2 certifier at thin (q,L,y0) to {worst_thin:.1e} "
               f"({checks} points), and the TM enclosure over the box q=0.5+/-1e-3, L=1.6+/-1e-3, "
               f"y0=1.08+/-4e-3 (radius {float(box.rad()):.3e}) CONTAINS the independently computed "
               f"exact D at all {inside} tested interior points")


def g3():
    checks = 0
    for (q0, q1, L0, L1) in [('0.30', '0.32', '1.30', '1.32'), ('0.88', '0.90', '1.30', '1.32'),
                             ('0.50', '0.51', '1.80', '1.85')]:
        ce, n, ahi, _ = R.box_data(q0, q1, L0, L1)
        ok(float((ce.L.full() - ahi).lower()) > 0, "a_hi is not below inf_box L")
        for q in [q0, q1, '%.6f' % ((float(q0) + float(q1)) / 2)]:
            for L in [L0, L1, '%.6f' % ((float(L0) + float(L1)) / 2)]:
                a = C.PHIinv(arb(q), C.PHI(arb(q), arb(L)) / arb(L))
                ok(float((ahi - a).lower()) > 0, f"a_hi < a(q,L) at q={q}, L={L}")
                checks += 1
    OUT.append(f"  G3 §3: the parameter-dependent fundamental domain is covered -- a_hi >= a(q,L) at "
               f"all {checks} sampled parameters of 3 boxes, and a_hi < inf_box L in each "
               f"(so [1,a_hi] contains [1,a(q,L)] and stays inside the orbit interval [1,L))")


def g4():
    rows = []
    for eta in ['0', '1e-4', '1e-3']:
        e = arb(eta)
        ce, n, ahi, ee = R.box_data(arb('0.7') - e, arb('0.7') + e,
                                    arb('1.5') - e, arb('1.5') + e, digits=9)
        R.set_box((ee[0], ee[1], arb('5e-5')))
        rt = float(ce.enclose(R.TMvar(arb('1.05005'), 2), n).rad())
        c2 = C.Cert(arb(0.7, float(e)) if float(e) else arb('0.7'),
                    arb(1.5, float(e)) if float(e) else arb('1.5'))
        r2 = float(c2.enclose(arb('1.05').union(arb('1.0501')), 56)[0].rad())
        rows.append((eta, rt, r2))
    (_, t0, o0), (_, t4, o4), (_, t3, o3) = rows
    ok(t3 < 0.05 and o3 > 10, f"eta=1e-3 radii unexpected: TM {t3}, round-2 {o3}")
    ok(o3 / t3 > 500, "the Taylor model is not at least 500x tighter at eta=1e-3")
    ok((t3 - t0) / (t4 - t0) > 15, "the Taylor-model excess does not grow faster than linearly")
    ok(o3 / o4 < 15, "the round-2 certifier is not growing linearly as reported")
    OUT.append("  G4 §2.4 MEASURED eta-scaling (round 2 §3.4(i) protocol, q=0.7, L=1.5, "
               "y0=[1.05,1.0501], digits=9, prec=400): radius of the D-enclosure "
               + ", ".join(f"eta={e}: TM {a:.3e} / round-2 {b:.3e}" for e, a, b in rows)
               + f" -- excess over eta=0 grows by x{(t3-t0)/(t4-t0):.0f} per decade for the TM "
                 f"(quadratic) against x{o3/o4:.1f} for round 2 (linear); {o3/t3:.0f}x tighter at eta=1e-3")


def g5():
    t = time.time()
    res = R.certify_region('0.50', '0.52', '1.30', '1.32', 0.7, digits=10)
    good, leaves, boxes, worst, bad, dep, ddep = res
    ok(good, f"reduced region certificate failed on {bad}")
    OUT.append(f"  G5 §4 REDUCED region certificate: D >= 0.7 on the fundamental domain y in [1,a_hi] "
               f"for EVERY (q,L) in [0.50,0.52]x[1.30,1.32]: {leaves} (q,L)-leaves, {boxes} "
               f"Taylor-model box evaluations, (q,L)-depth {dep}, y0-depth {ddep}, "
               f"certified min D >= {float(arb(worst)):.5f}, {time.time()-t:.1f}s "
               f"-- hence d_a T_q(a,h) > 0 for every real h > 0 at every base of that box")


def g6():
    rows = [('0.9', '1.2', 0.91796), ('0.7', '1.3', 0.75486), ('0.5', '1.6', 0.94785)]
    out = []
    for (q, L, r2min) in rows:
        good, boxes, worst, dep = R.certify_domain(q, q, L, L, 0.7, digits=9)
        ok(good, f"region certifier failed at round-2's point (q,L)=({q},{L})")
        ok(float(arb(worst)) >= 0.7, "certified bound below c")
        out.append(f"(q,L)=({q},{L}) minD>={float(arb(worst)):.5f} vs round-2 table {r2min}")
    OUT.append("  G6 §4 cross-check against round 2 Thm 3.3's point certificates (all inside the "
               "certified region): the region certifier re-certifies D >= 0.7 on the full "
               "fundamental domain at " + "; ".join(out))


if __name__ == '__main__':
    print(f"test_base_monotonicity_region.py  (card d67cee32, theorems/base_monotonicity_region.md), "
          f"arb prec={ctx.prec}")
    seen = 0
    for f in (g1, g2, g3, g4, g5, g6):
        f()
        while seen < len(OUT):
            print(OUT[seen], flush=True); seen += 1
    print("ALL PASS")
