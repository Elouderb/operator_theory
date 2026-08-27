#!/usr/bin/env python
"""Certified (arb ball) lower bounds for D on the forward orbit -- card b30a65cb, route R3.

Everything here is RIGOROUS: every quantity is an arb ball provably containing the exact
value, and every truncated limit carries an explicit tail bound proved in
theorems/base_monotonicity_round2.md (Prop. 1.1, Thm. 2.1, Prop. 3.1).

Parameterisation.  The upper half of the base window is exactly L in (1, e) for every
q in (0,1]:  lambda = Phi_q(L)/((1-q)L+q), and lambda = 1 iff L = e.  Given (q, L),
Phi_q(a) = Phi_q(L)/L fixes the base a, and the orbit is y_{k+1} = Phi_q^{-1}(y_k Phi_q(a))
started at y_0 in [1, a] -- one fundamental domain; Prop. 1.8 extends the bound to all of O_+.

Series are evaluated in the width-stable regularised form (hatS, hatE): S_n and E_n each
diverge like n*sigma_inf and only their difference converges, so the divergent part is
cancelled symbolically before any interval arithmetic is done.
"""
from flint import arb, arf, ctx

# Referee round 1 (F4): the module fixes its own working precision, so that the published
# tables reproduce from the module alone.  At python-flint's default 53 bits the truncation
# recursion exits early (see `enclose`) and the enclosures are ~1e-4 wide instead of ~1e-19.
PREC = 400
ctx.prec = PREC


def PHI(q, y):
    return (1 - q) * y + q * y.log()


def dPHI(q, y):
    return (1 - q) + q / y


def _phiinv_raw(q, u, one):
    if one:
        return u.exp()
    c = (1 - q) / q
    return (c * (u / q).exp()).lambertw() / c


def PHIinv(q, u, one=False):
    """y > 0 with Phi_q(y) = u:  y = W(c e^{u/q})/c, c = (1-q)/q;  y = e^u at q = 1.

    Phi_q^{-1} is strictly increasing in u, so the tightest enclosure of an interval of u is
    the hull of the images of its endpoints.  Evaluating the ball directly instead loses about
    50% of the radius per call inside arb's lambertw, which compounds along the orbit and is
    what makes a naive implementation useless on boxes.
    """
    if float(u.rad()) == 0.0:
        return _phiinv_raw(q, u, one)
    return hull(_phiinv_raw(q, arb(u.lower()), one), _phiinv_raw(q, arb(u.upper()), one))


def hull(a, b):
    return arb.union(a, b)


def Qderivs(q, y):
    """(Q', Q'', Q''') at s = ln Phi_q(y): closed forms of Lemma 2.3 and Lemma 1.6."""
    Ph = PHI(q, y)
    g = (1 - q) * y + q                       # = y Phi'(y)
    N = (1 - q) * (2 - y.log()) + q / y
    P0 = Ph / g
    P1 = q * N / g**2
    P2 = q / g**2 * (-g / y**2 - 2 * (1 - q) * N / g)
    m = y * Ph / g
    mp = 1 + q * Ph / g**2
    return P0, m * P1, m * (mp * P1 + m * P2)


def isect(a, b):
    """Intersect two enclosures of the SAME quantity.

    Referee round 1 (F3): an empty intersection is proof that one of the two mean value forms
    is wrong, so it must propagate, never be swallowed.  `arb.intersection` raises ValueError.
    """
    return arb.intersection(a, b)


class Cert:
    """Rigorous enclosures for the upper half.  q, L are arb balls (possibly wide = a box)."""

    def __init__(self, q, L, one=False):
        self.q, self.L, self.one = q, L, one
        self.PhL = PHI(q, L)
        self.lam = self.PhL / ((1 - q) * L + q)
        self.Pha = self.PhL / L
        self.lnlam = self.lam.log()
        self.Dstar = -self.lnlam / (1 - self.lam)
        self.dss = 1 / (1 - self.lam)
        _, self.Q2s, self.Q3s = Qderivs(q, L)
        self.C = self.Q2s * self.dss / (self.lam * self.lnlam)
        self.sinf = self.Q2s * self.dss / self.lam
        self.Xi_inf = self.Q2s * (1 - self.lam + self.lnlam) / (
            self.lam * (1 - self.lam) ** 2 * self.lnlam)

    def Qbracket(self):
        """Q = Q'''(s*)(1-lam) + Q''(s*)^2 (2lam-1)/lam  -- sign of eps''(s*), Thm. 1.4."""
        return self.Q3s * (1 - self.lam) + self.Q2s**2 * (2 * self.lam - 1) / self.lam

    def step(self, y, Delta):
        ynew = PHIinv(self.q, y * self.Pha, self.one)
        mvt = Delta * self.Pha / dPHI(self.q, hull(ynew, self.L))
        return ynew, isect(mvt, ynew - self.L)

    def u_of(self, Delta):
        """u = s - s* = ln(Phi(y)/Phi(L)) from Delta = y - L, no cancellation."""
        d = (1 - self.q) * Delta + self.q * (1 + Delta / self.L).log()
        return (1 + d / self.PhL).log()

    def enclose(self, y0, n):
        """Enclosure of (D, v, Xi) at the orbit point y0, truncating the limit at index n."""
        q, L, lam, dss = self.q, self.L, self.lam, self.dss
        UNIT = hull(arb(0), arb(1))
        y, Dl = y0, y0 - L
        u = u0 = self.u_of(Dl)
        e, d = -dss, arb(0)
        hS, hE, prodv = arb(0), -dss / u, arb(1)
        used = 0
        thin = float(y0.rad()) == 0.0 and float(self.L.rad()) == 0.0 and float(q.rad()) == 0.0
        for k in range(n):
            if not float(u.abs_lower()) > 0:
                # u_k no longer excludes 0.  For a box this is the intended exit (the tail bound
                # of Prop. 3.1 then covers indices >= used, and the wide result forces a split).
                # For an exactly given (q, L, y0) it can only mean the working precision is too
                # low for the requested n -- referee round 1 (F2) -- so refuse silently accepting
                # a shorter recursion.
                if thin:
                    raise RuntimeError(
                        f"enclose: truncation recursion broke at k={k} of n={n} on an exact "
                        f"input; raise ctx.prec (currently {ctx.prec}) or lower n")
                break
            used = k + 1
            p, Q2k, _ = Qderivs(q, y)
            ynext, Dnext = self.step(y, Dl)
            unext = self.u_of(Dnext)
            hl = hull(y, L)
            Q2bar = Qderivs(q, hl)[1]
            Q3bar = Qderivs(q, hl)[2]
            pml = isect(p - lam, Q2bar * u)                       # p_k - lambda  (<0)
            w = isect(isect(unext / u, p - Q2bar * u / 2), hull(p, lam))
            wmp = isect(w - p, -(Q2bar * u) / 2)                  # w_k - p_k  (>0)
            pw = isect(p / w, UNIT)
            prodv *= 1 + isect(wmp / p, hull(arb(0), lam / p - 1))
            dQ2 = isect(Q2k - self.Q2s, Q3bar * u)               # Q''(s_k) - Q''(s*)
            hS += (lam * d * dQ2 + self.Q2s * (lam * e - dss * pml)) / (p * lam)
            Q2d = isect(pml / u - self.Q2s, Q2bar - self.Q2s)     # Q''(zeta_k) - Q''(s*)
            lmw = isect(lam - w, -(pml + wmp))
            hE = pw * hE + k * self.sinf * (-wmp / w) + dss / (w * lam) * (
                lam * Q2d + self.Q2s * lmw)
            e = p * e + pml * dss
            d = p * d + 1
            y, Dl, u = ynext, Dnext, unext
        # ------------------------------------------------------------- rigorous tails
        hl = hull(y, L)
        M2 = arb(Qderivs(q, hl)[1].abs_upper())
        M3 = arb(Qderivs(q, hl)[2].abs_upper())
        pn = arb(Qderivs(q, y)[0].lower())
        au, ae = arb(u.abs_upper()), arb(e.abs_upper())
        lu = arb((1 - lam).lower())                              # lower bound on 1 - lambda
        lam_lo, lam_hi = arb(lam.lower()), arb(lam.upper())
        gam = 1 - M2 * au / (lam_lo * lu)
        self.n_used = used
        if not float(gam.lower()) > 0 or not float(pn) > 0:
            inf = arb(0, float('inf'))
            return inf, inf, inf
        aE = arb((hE + used * self.sinf).abs_upper())      # referee round 1 (F2): `used`, not `n`
        tail = (M2 / pn * (ae / lu + M2 * au * dss.abs_upper() / lu**2)
                + arb(dss.abs_upper()) * au * (M3 / pn + M2**2 / pn**2) / lu
                + M2 * au / (pn * gam) * (aE / lu + M2 * arb(dss.abs_upper()) * lam_hi / lu**2))
        tail = arb(0, tail.abs_upper())
        tv = hull(arb(1), (M2 * au / (pn * lu)).exp())
        v = self.lnlam * u0 * prodv * tv
        Binf = hS - hE - self.C + tail
        D = -v * Binf
        return D, v, (D - self.Dstar) / v


# --------------------------------------------------------------------- drivers
def n_for(lam, digits=14):
    """Truncation index making the geometric factor lambda^n ~ 10^{-digits}."""
    from math import log
    lm = float(lam.upper())
    return max(20, min(6000, int(digits * 2.302585 / (-log(lm))) + 10))


def certify_orbit(q, L, c, one=False, max_depth=26, digits=14, budget=400000, y_start=None):
    """Adaptive bisection of the fundamental domain y0 in [1, a]: prove  D >= c  there.

    Returns (ok, boxes, worst_lower_bound, deepest_level).  By Prop. 1.8 a positive result
    upgrades to  D >= min(c, -ln lambda)  on the whole forward orbit O_+.
    """
    ce = Cert(q, L, one)
    n = n_for(ce.lam, digits)
    lo0 = arb(1) if y_start is None else arb(y_start)
    # Referee round 1 (F5): evaluate Phi_q^{-1} on the WHOLE q-ball and take its upper endpoint.
    # Using q.lower() returns the smallest base in the box (Phi_q^{-1}(u) is increasing in q for
    # u > 0), which silently under-covers the fundamental domain: on q in [0.4,0.6], L = 1.6 it
    # gives a_hi = 1.18217924 against a true supremum 1.41739616 -- 0.235 of [1,a] unexamined.
    # Phi_q(y) = y + q(ln y - y) is strictly DEcreasing in q for y > 1, so Phi_q^{-1}(u) is
    # strictly INcreasing in q: the supremum over the box is attained at q.upper().
    a_hi = arb(PHIinv(arb(q.upper()), arb((lo0 * ce.Pha).upper()), one).upper())   # >= f(lo0)
    stack = [(lo0, a_hi, 0)]
    boxes, worst, deepest = 0, None, 0
    while stack:
        lo, hi, dep = stack.pop()
        y0 = hull(lo, hi)
        D = ce.enclose(y0, n)[0]
        boxes += 1
        deepest = max(deepest, dep)
        lb = D.lower()
        if lb == lb and lb >= arf(c):                      # NaN-safe, exact arf comparison (F7)
            worst = lb if worst is None else min(worst, lb, key=float)
            continue
        if dep >= max_depth or boxes > budget:
            return False, boxes, lb, deepest
        mid = (lo + hi) / 2
        stack.append((lo, mid, dep + 1))
        stack.append((mid, hi, dep + 1))
    return True, boxes, worst, deepest


def certify_Qbracket(q0, q1, L0, L1, max_depth=24, budget=200000):
    """Prove  Q = Q'''(s*)(1-lam) + Q''(s*)^2(2lam-1)/lam > 0  on [q0,q1] x [L0,L1]."""
    stack = [(arb(q0), arb(q1), arb(L0), arb(L1), 0)]
    boxes, worst, deepest = 0, None, 0
    while stack:
        a0, a1, b0, b1, dep = stack.pop()
        br = Cert(hull(a0, a1), hull(b0, b1)).Qbracket()
        boxes += 1
        deepest = max(deepest, dep)
        lb = br.lower()
        if lb == lb and lb > arf(0):                       # exact arf comparison (F7)
            worst = lb if worst is None else min(worst, lb, key=float)
            continue
        if dep >= max_depth or boxes > budget:
            return False, boxes, lb, deepest
        am, bm = (a0 + a1) / 2, (b0 + b1) / 2
        if float(a1 - a0) > float(b1 - b0):
            stack += [(a0, am, b0, b1, dep + 1), (am, a1, b0, b1, dep + 1)]
        else:
            stack += [(a0, a1, b0, bm, dep + 1), (a0, a1, bm, b1, dep + 1)]
    return True, boxes, worst, deepest
