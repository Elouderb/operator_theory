#!/usr/bin/env python
"""Certified (Taylor-model) lower bounds for D over PARAMETER REGIONS -- card d67cee32.

Companion to `tests/certify_base_monotonicity.py` (card b30a65cb, route R3), which certifies
D >= c on the fundamental domain y in [1,a] at EXACTLY GIVEN (q,L).  Section 3.4(i) of
`theorems/base_monotonicity_round2.md` measured why that certifier cannot be run on a
(q,L)-box: the enclosure radius of D grows like 3e4 * eta, because the fixed point s*(q,L)
moves with the parameter while |u_k| = |s_k - s*| ~ lambda^k -> 0, so an absolute
parameter-induced uncertainty eta gives u_k a RELATIVE width eta*lambda^{-k}.

This module replaces the ball evaluation by an order-1 TAYLOR MODEL in the three box
variables (q, L, y0):  every quantity X is carried as

    X(delta) in  c0 + g1*d1 + g2*d2 + g3*d3 + r,     d_i in [-eta_i, eta_i],

with c0, g_i narrow arb balls evaluated at the box CENTRE and r a rigorous remainder ball.
The first-order motion of s* is then represented exactly by the g_i, and only r -- which is
O(eta^2) -- is inflated by the interval arithmetic.  Two structural cancellations must be
kept for r to inherit the geometric decay r_k = O(eta^2 lambda^k) (without which the
divisions by u_k explode exactly as before); they are written in cancellation-free closed
form in `RegCert.enclose`:

    Delta_k := y_k - L        (implicit solve, no subtraction of nearly equal numbers)
    Q'(s_k) - lambda = q[ (1-q)(1-ln L) Delta_k + g_L ln(1 + Delta_k/L) ] / (g_k g_L).

Everything else is a plain Taylor-model operation.  The truncation tails of Prop. 3.1 are
evaluated in ordinary ball arithmetic (they are ~1e-10, so an O(eta) sloppiness there is
irrelevant).

Parametrisation (identical to round 2 §3, re-verified in theorems/base_monotonicity_region.md §1):
    s = ln Phi_q(y),  tau = ln Phi_q(a),  Q = ln . Phi_q^{-1} . exp,  H_tau = Q + tau;
    upper half  <=>  L in (1, e);  s* = ln Phi_q(L);  lambda = Q'(s*) = Phi_q(L)/((1-q)L+q);
    Phi_q(a) = Phi_q(L)/L;  s_0 = ln(1-q).
"""
from flint import arb, arf, ctx

PREC = 400
ctx.prec = PREC

NV = 3                      # box variables: 0 = q, 1 = L, 2 = y0
_DEL = [arb(0), arb(0), arb(0)]     # symmetric balls [-eta_i, eta_i]


def set_box(etas):
    """Install the half-widths (eta_q, eta_L, eta_y0) of the current box."""
    global _DEL
    _DEL = [arb(0, e) if e else arb(0) for e in etas]


def _lin(g):
    return g[0] * _DEL[0] + g[1] * _DEL[1] + g[2] * _DEL[2]


class TM:
    """Order-1 Taylor model in the three box variables with a rigorous remainder ball."""

    __slots__ = ('c0', 'g', 'r')

    def __init__(self, c0, g=None, r=None):
        self.c0 = c0
        self.g = g if g is not None else [arb(0), arb(0), arb(0)]
        self.r = r if r is not None else arb(0)

    # ---- conversions ------------------------------------------------------
    def full(self):
        """Ball containing X(delta) for every delta in the box."""
        return self.c0 + _lin(self.g) + self.r

    def dev(self):
        """Ball containing X(delta) - c0 (the 'small part')."""
        return _lin(self.g) + self.r

    def rng(self):
        f = self.full()
        return arb.union(self.c0, f)

    # ---- arithmetic -------------------------------------------------------
    def __add__(s, o):
        if not isinstance(o, TM):
            return TM(s.c0 + o, list(s.g), s.r)
        return TM(s.c0 + o.c0, [s.g[i] + o.g[i] for i in range(NV)], s.r + o.r)

    __radd__ = __add__

    def __neg__(s):
        return TM(-s.c0, [-x for x in s.g], -s.r)

    def __sub__(s, o):
        if not isinstance(o, TM):
            return TM(s.c0 - o, list(s.g), s.r)
        return TM(s.c0 - o.c0, [s.g[i] - o.g[i] for i in range(NV)], s.r - o.r)

    def __rsub__(s, o):
        return (-s) + o

    def __mul__(s, o):
        if not isinstance(o, TM):
            return TM(s.c0 * o, [x * o for x in s.g], s.r * o)
        La, Lb = _lin(s.g), _lin(o.g)
        c0 = s.c0 * o.c0
        g = [s.c0 * o.g[i] + s.g[i] * o.c0 for i in range(NV)]
        r = La * Lb + s.r * (o.c0 + Lb + o.r) + o.r * (s.c0 + La)
        return TM(c0, g, r)

    __rmul__ = __mul__

    def inv(s):
        c0, d = s.c0, s.dev()
        rg = arb.union(c0, c0 + d)
        if not float(rg.abs_lower()) > 0:
            raise ZeroDivisionError('TM.inv: enclosure straddles 0')
        ic = 1 / c0
        ic2 = ic * ic
        dmax = arb(d.abs_upper())
        d2 = arb.union(arb(0), dmax * dmax)
        return TM(ic, [-x * ic2 for x in s.g], -s.r * ic2 + d2 * ic2 / rg)

    def __truediv__(s, o):
        if not isinstance(o, TM):
            return s * (1 / o)
        return s * o.inv()

    def __rtruediv__(s, o):
        return s.inv() * o

    def log(s):
        c0, d = s.c0, s.dev()
        rg = arb.union(c0, c0 + d)
        if not float(rg.abs_lower()) > 0:
            raise ZeroDivisionError('TM.log: enclosure straddles 0')
        dmax = arb(d.abs_upper())
        d2 = arb.union(arb(0), dmax * dmax)
        return TM(c0.log(), [x / c0 for x in s.g], s.r / c0 - d2 / (2 * rg * rg))


def TMc(x):
    """Taylor model of a constant (a thin arb, or a ball folded into the remainder)."""
    x = arb(x)
    if float(x.rad()) == 0.0:
        return TM(x)
    return TM(arb(x.mid()), None, arb(0, x.rad()))


def TMvar(centre, i):
    """Taylor model of the i-th box variable, centred at `centre`."""
    g = [arb(0), arb(0), arb(0)]
    g[i] = arb(1)
    return TM(arb(centre), g)


def _phiinv_thin(q, u):
    """y > 0 with Phi_q(y) = u, for thin q in (0,1), u: y = W(c e^{u/q})/c, c = (1-q)/q."""
    c = (1 - q) / q
    return (c * (u / q).exp()).lambertw() / c


class RegCert:
    """Rigorous Taylor-model enclosures on a (q, L, y0)-box of the upper half, q < 1."""

    def __init__(self, q, L):
        self.q, self.L = q, L
        self.lnL = L.log()
        self.PhL = (1 - q) * L + q * self.lnL          # Phi_q(L) = e^{s*}
        self.gL = (1 - q) * L + q                      # g(L) = L Phi_q'(L)
        self.lam = self.PhL / self.gL                  # lambda = Q'(s*)
        self.Pha = self.PhL / L                        # Phi_q(a) = e^{tau}
        self.lnlam = self.lam.log()
        self.Dstar = -self.lnlam / (1 - self.lam)
        self.dss = (1 - self.lam).inv()                # d s*/d tau = 1/(1-lambda)
        self.Q2s, self.Q3s = self.Q23(L)
        self.C = self.Q2s * self.dss / (self.lam * self.lnlam)
        self.sinf = self.Q2s * self.dss / self.lam

    def Q23(self, y):
        """(Q'', Q''') at s = ln Phi_q(y): Lemma 2.3 and Lemma 1.6 closed forms."""
        q = self.q
        Ph = (1 - q) * y + q * y.log()
        g = (1 - q) * y + q
        N = (1 - q) * (2 - y.log()) + q / y
        gi = g.inv()
        gi2 = gi * gi
        P1 = q * N * gi2
        P2 = q * gi2 * (-g / (y * y) - 2 * (1 - q) * N * gi)
        m = y * Ph * gi
        mp = 1 + q * Ph * gi2
        return m * P1, m * (mp * P1 + m * P2)

    def _delta_next(self, beta, y_prev):
        """TM solving  (1-q)D + q ln(1 + D/L) = beta  for D = y_{k+1} - L  (implicit, no
        cancellation).  Rigour: linearise at the box centre, then bound the exact minus the
        linearised solution by the mean value theorem in D at fixed (q, L)."""
        q0, L0 = self.q.c0, self.L.c0
        b0 = beta.c0
        # -- centre value, then one Newton polish (both at PREC bits)
        # The coefficients below are APPROXIMATIONS (midpoints): rigour comes solely from
        # the residual bound at the end, so no enclosure is lost.  Keeping them thin is
        # essential -- a Newton step in ball arithmetic DOUBLES the radius, and along a
        # 200-step orbit that alone destroyed the certificate (radius x8 per step).
        D0 = arb((_phiinv_thin(q0, self.PhL.c0 + b0) - L0).mid())
        for _ in range(2):
            y0 = L0 + D0
            D0 = arb((D0 - ((1 - q0) * D0 + q0 * (1 + D0 / L0).log() - b0)
                      / ((1 - q0) + q0 / y0)).mid())
        y0 = L0 + D0
        dG = (1 - q0) + q0 / y0                       # dG/dD
        dGq = -D0 + (1 + D0 / L0).log()               # dG/dq
        dGL = -q0 * D0 / (L0 * y0)                    # dG/dL
        g = [arb(((beta.g[0] - dGq) / dG).mid()), arb(((beta.g[1] - dGL) / dG).mid()),
             arb((beta.g[2] / dG).mid())]
        Dlin = TM(D0, g)
        res = (1 - self.q) * Dlin + self.q * (1 + Dlin / self.L).log() - beta
        yr = arb.union((self.L + Dlin).full(), arb.union(y_prev.full(), self.L.full()))
        dGr = (1 - self.q.full()) + self.q.full() / yr
        if not float(dGr.abs_lower()) > 0:
            raise ZeroDivisionError('_delta_next: dG/dD straddles 0')
        return TM(D0, g, -res.full() / dGr)

    def _shat(self, X):
        """S(X) := (ln(1+X)/X - 1)/X, i.e. -1/2 + X/3 - X^2/4 + ...

        For |X| <= 1/4 the SERIES is used, so that the remainder of S is O(eta^2)*|X|^0
        rather than O(eta^2/|X|): this is the step that stops the relative remainder of
        u_k = s_k - s* from being amplified by 1/|u_k| when it is divided out.  Without it
        every Delta_k-cancelled quantity below inherits a k^2 eta^2 RELATIVE error and the
        (neutrally stable) hatE recursion accumulates it to n^3 eta^2 -- measured, §4.
        """
        from math import log, ceil
        th = float(X.full().abs_upper())
        if th <= 0.25:
            J = 2 if th <= 0 else min(30, max(2, ceil(16 * 2.302585 / log(1 / th))))
            P = TMc(arb((-1)**J) / (J + 1))
            for j in range(J - 1, 0, -1):
                P = X * P + arb((-1)**j) / (j + 1)
            rem = arb(th)**J / ((J + 2) * (1 - arb(th)))
            return P + TMc(arb(0, rem.upper()))
        if not float(X.full().abs_lower()) > 0:
            raise ZeroDivisionError('_shat: |X| > 1/4 but the enclosure straddles 0')
        return ((1 + X).log() / X - 1) / X

    def enclose(self, y0, n):
        """Ball enclosing D(q, L, y0) over the whole box, truncating Thm. 2.1 at index n.

        All Delta_k-order cancellations are carried in CLOSED factored form (§2 of
        theorems/base_monotonicity_region.md):  with  x = Delta/L,  t = ln(1+x)/x,
        pi = (g_L + q x that)/L,  d = Delta*pi,  z = d/Phi_L,  sig = ln(1+z)/z,  u = z*sig,
                Q'(s_k) - lambda = Delta * phat,     phat = q(N_L + g_L x that/L)/(g_k g_L),
                (Q'(s_k)-lambda)/u_k = phat*Phi_L/(pi*sig)          (Delta cancels exactly),
                w_k = u_{k+1}/u_k = Phi_a sig_{k+1}/(pi_k sig_k)    (Delta cancels exactly),
                lambda - w_k = Phi_a[q x that sig + g_L(z hsig - z' hsig')]/(g_L pi sig).
        """
        q, L, lam, dss, Q2s = self.q, self.L, self.lam, self.dss, self.Q2s
        PhL, gL, lnL, Pha = self.PhL, self.gL, self.lnL, self.Pha
        NL = (1 - q) * (2 - lnL) + q / L
        Dl = y0 - L
        x = Dl / L
        ht = self._shat(x)
        pi = (gL + q * x * ht) / L
        d = Dl * pi
        z = d / PhL
        hs = self._shat(z)
        sig = 1 + z * hs
        u = u0 = z * sig
        ek, dk = -dss, TMc(0)
        hS, hE, prodv = TMc(0), -dss / u, TMc(1)
        for k in range(n):
            y = L + Dl
            g_k = gL + (1 - q) * Dl
            gki = g_k.inv()
            p = (PhL + d) * gki
            N_k = (1 - q) * (2 - y.log()) + q / y
            Q2k = (y * (PhL + d) * gki) * (q * N_k * gki * gki)
            phat = q * (NL + gL * x * ht / L) * gki / gL
            pml = Dl * phat                                     # Q'(s_k) - lambda
            Q2z = phat * PhL / (pi * sig)                       # Q''(zeta_k) = pml/u
            # ---- one step of the orbit, in the Delta-chart
            d_n = Dl * Pha
            Dl_n = self._delta_next(d_n, y)
            x_n = Dl_n / L
            ht_n = self._shat(x_n)
            pi_n = (gL + q * x_n * ht_n) / L
            z_n = d_n / PhL
            hs_n = self._shat(z_n)
            sig_n = 1 + z_n * hs_n
            u_n = z_n * sig_n
            piv = (pi * sig).inv()
            w = Pha * sig_n * piv
            lmw = Pha * (q * x * ht * sig + gL * (z * hs - z_n * hs_n)) * piv / gL
            wmp = -lmw - pml
            prodv = prodv * (1 + wmp / p)
            hS = hS + (lam * dk * (Q2k - Q2s) + Q2s * (lam * ek - dss * pml)) / (p * lam)
            hE = (p / w) * hE + (k * self.sinf) * (-wmp / w) + \
                dss / (w * lam) * (lam * (Q2z - Q2s) + Q2s * lmw)
            ek = p * ek + pml * dss
            dk = p * dk + 1
            Dl, x, ht, pi, d, z, hs, sig, u = Dl_n, x_n, ht_n, pi_n, d_n, z_n, hs_n, sig_n, u_n
        return self._finish(L + Dl, u, u0, ek, hS, hE, prodv, n)

    def _finish(self, y, u, u0, ek, hS, hE, prodv, n):
        """Prop. 3.1 truncation tails, evaluated in ordinary ball arithmetic."""
        INF = arb(0, float('inf'))
        lam_f, qi, Li, yi = self.lam.full(), self.q.full(), self.L.full(), y.full()
        lu = arb((1 - lam_f).lower())
        lam_lo, lam_hi = arb(lam_f.lower()), arb(lam_f.upper())
        Q2h, Q3h = _q23_int(qi, arb.union(yi, Li))
        M2, M3 = arb(Q2h.abs_upper()), arb(Q3h.abs_upper())
        pn = arb((((1 - qi) * yi + qi * yi.log()) / ((1 - qi) * yi + qi)).lower())
        au, ae = arb(u.full().abs_upper()), arb(ek.full().abs_upper())
        dssu = arb(self.dss.full().abs_upper())
        if not (float(lu) > 0 and float(pn) > 0):
            return INF
        gam = 1 - M2 * au / (lam_lo * lu)
        if not float(gam.lower()) > 0:
            return INF
        aE = arb((hE.full() + n * self.sinf.full()).abs_upper())
        tail = (M2 / pn * (ae / lu + M2 * au * dssu / lu**2)
                + dssu * au * (M3 / pn + M2**2 / pn**2) / lu
                + M2 * au / (pn * gam) * (aE / lu + M2 * dssu * lam_hi / lu**2))
        tail = arb(0, tail.abs_upper())
        tv = arb.union(arb(1), (M2 * au / (pn * lu)).exp())
        vtm = self.lnlam * u0 * prodv
        return -(vtm * (hS - hE - self.C)).full() * tv - (vtm.full() * tv) * tail


def _q23_int(q, y):
    """(Q'', Q''') in plain ball arithmetic (used for the tail constants M2, M3)."""
    Ph = (1 - q) * y + q * y.log()
    g = (1 - q) * y + q
    N = (1 - q) * (2 - y.log()) + q / y
    P1 = q * N / g**2
    P2 = q / g**2 * (-g / y**2 - 2 * (1 - q) * N / g)
    m = y * Ph / g
    mp = 1 + q * Ph / g**2
    return m * P1, m * (mp * P1 + m * P2)


# --------------------------------------------------------------------- drivers
def n_for(lam_hi, digits=10):
    from math import log
    lh = float(lam_hi)
    if not 0 < lh < 1:
        raise ValueError('n_for: lambda enclosure does not lie in (0,1)')
    return max(20, min(8000, int(digits * 2.302585 / (-log(lh))) + 10))


def _centre_halfwidth(a, b):
    """Centre m and half-width e with [a.lower(), b.upper()] subset [m-e, m+e], exactly."""
    a, b = arb(a), arb(b)
    m = arb(((a + b) / 2).mid())
    e = arb(arb.union(m - arb(a.lower()), arb(b.upper()) - m).abs_upper())
    return m, e


def box_data(q0, q1, L0, L1, digits=10):
    """Install the (q,L) half-widths, build the RegCert of the box, return (ce, n, a_hi, etas)."""
    qm, eq = _centre_halfwidth(q0, q1)
    Lm, eL = _centre_halfwidth(L0, L1)
    set_box((eq, eL, arb(0)))
    ce = RegCert(TM(qm, [arb(1), arb(0), arb(0)]), TM(Lm, [arb(0), arb(1), arb(0)]))
    n = n_for(ce.lam.full().upper(), digits)
    # sup over the box of a = Phi_q^{-1}(Phi_q(L)/L):  Phi_q^{-1} is increasing in u and in q
    a_hi = arb(_phiinv_thin(qm + eq, arb(ce.Pha.full().upper())).upper())
    return ce, n, a_hi, (eq, eL)


def certify_domain(q0, q1, L0, L1, c, max_depth=20, digits=10, budget=200000, y_start=None):
    """D >= c on y0 in [1, a_hi] for EVERY (q,L) in the box, where a_hi >= sup_box a(q,L)
    and a_hi < inf_box L (so the whole fundamental domain y in [1,a] is covered and stays
    inside the orbit interval).  Returns (ok, boxes, worst_lower_bound, deepest).
    Prop. 1.8 then gives D >= min(c, -ln lambda) on the whole forward orbit for every
    parameter of the box."""
    try:
        ce, n, a_hi, (eq, eL) = box_data(q0, q1, L0, L1, digits)
    except (ValueError, ZeroDivisionError, OverflowError):
        return False, 0, None, 0
    if not float((ce.L.full() - a_hi).lower()) > 0:
        return False, 0, None, 0            # a_hi would leave the orbit interval [1,L)
    lo0 = arb(1) if y_start is None else arb(y_start)
    stack = [(lo0, a_hi, 0)]
    boxes, worst, deepest = 0, None, 0
    while stack:
        lo, hi, dep = stack.pop()
        mid, rad = _centre_halfwidth(lo, hi)
        set_box((eq, eL, rad))
        boxes += 1
        deepest = max(deepest, dep)
        try:
            lb = ce.enclose(TMvar(mid, 2), n).lower()
        except (ZeroDivisionError, ValueError, OverflowError):
            lb = arf(float('-inf'))
        if lb == lb and lb >= arf(c):
            worst = lb if worst is None else min(worst, lb, key=float)
            continue
        if dep >= max_depth or boxes > budget:
            return False, boxes, lb, deepest
        stack.append((lo, mid, dep + 1))
        stack.append((mid, hi, dep + 1))
    return True, boxes, worst, deepest


def certify_region(q0, q1, L0, L1, c, max_depth=26, dom_depth=12, digits=10,
                   budget=200000, max_boxes=10**9, verbose=False):
    """Adaptive bisection of the (q,L) rectangle; each leaf is certified by certify_domain.
    Returns (ok, leaves, domain_boxes, worst, failed_rect, qL_depth, y_depth)."""
    stack = [(arb(q0), arb(q1), arb(L0), arb(L1), 0)]
    leaves, dboxes, worst, deepest, ddeep = 0, 0, None, 0, 0
    while stack:
        a0, a1, b0, b1, dep = stack.pop()
        ok, bx, w, dd = certify_domain(a0, a1, b0, b1, c, dom_depth, digits, budget)
        dboxes += bx
        ddeep = max(ddeep, dd)
        if ok:
            leaves += 1
            deepest = max(deepest, dep)
            if w is not None:
                worst = w if worst is None else min(worst, w, key=float)
            if verbose:
                print('  ok q=[%.6f,%.6f] L=[%.6f,%.6f] boxes=%d minD>=%.5f'
                      % (float(a0), float(a1), float(b0), float(b1), bx, float(arb(w))),
                      flush=True)
            continue
        if dep >= max_depth or dboxes > max_boxes:
            return (False, leaves, dboxes, worst,
                    (float(a0), float(a1), float(b0), float(b1)), dep, ddeep)
        am, bm = arb(((a0 + a1) / 2).mid()), arb(((b0 + b1) / 2).mid())
        if float(a1 - a0) > float(b1 - b0) / 2:
            stack += [(a0, am, b0, b1, dep + 1), (am, a1, b0, b1, dep + 1)]
        else:
            stack += [(a0, a1, b0, bm, dep + 1), (a0, a1, bm, b1, dep + 1)]
    return True, leaves, dboxes, worst, None, deepest, ddeep


def _tile(job):
    import time
    q0, q1, L0, L1, c, kw = job
    t = time.time()
    ok, lv, bx, w, bad, dp, dd = certify_region(q0, q1, L0, L1, c, **kw)
    return (q0, q1, L0, L1, ok, lv, bx,
            float(arb(w).lower()) if w is not None else None, bad, dp, dd, time.time() - t)


def certify_tiles(q0, q1, L0, L1, c, nq, nL, workers=20, **kw):
    """Split the rectangle into nq x nL tiles and certify them in parallel.
    Returns (ok, tiles_ok, leaves, domain_boxes, worst, failures, wall_seconds)."""
    import time
    from multiprocessing import Pool
    q0, q1, L0, L1 = float(q0), float(q1), float(L0), float(L1)
    jobs = []
    for i in range(nq):
        for j in range(nL):
            jobs.append((q0 + (q1 - q0) * i / nq, q0 + (q1 - q0) * (i + 1) / nq,
                         L0 + (L1 - L0) * j / nL, L0 + (L1 - L0) * (j + 1) / nL, c, kw))
    # longest-processing-time-first: cost grows steeply with L (lambda -> 1) and with 1/q
    jobs.sort(key=lambda j: (j[3], -j[1]), reverse=True)
    t0 = time.time()
    ok_all, leaves, dboxes, worst, fails, done = True, 0, 0, None, [], 0
    with Pool(workers) as pool:
        for res in pool.imap_unordered(_tile, jobs):
            a0, a1, b0, b1, ok, lv, bx, w, bad, dp, dd, el = res
            done += 1
            leaves += lv
            dboxes += bx
            if w is not None:
                worst = w if worst is None else min(worst, w)
            if not ok:
                ok_all = False
                fails.append((a0, a1, b0, b1, bad))
            print('[%3d/%3d] q=[%.4f,%.4f] L=[%.4f,%.4f] %s leaves=%5d boxes=%6d '
                  'minD>=%s %.1fs' % (done, len(jobs), a0, a1, b0, b1,
                                      'OK  ' if ok else 'FAIL',
                                      lv, bx, ('%.5f' % float(arb(w))) if w is not None else '--',
                                      el), flush=True)
    return ok_all, done - len(fails), leaves, dboxes, worst, fails, time.time() - t0


if __name__ == '__main__':
    import sys
    a = sys.argv[1:]
    if not a:
        print(__doc__)
    else:
        q0, q1, L0, L1, c = a[0], a[1], a[2], a[3], float(a[4])
        nq, nL = (int(a[5]), int(a[6])) if len(a) > 6 else (8, 20)
        wk = int(a[7]) if len(a) > 7 else 20
        dg = int(a[8]) if len(a) > 8 else 10
        mb = int(a[9]) if len(a) > 9 else 10**9
        r = certify_tiles(q0, q1, L0, L1, c, nq, nL, wk, digits=dg, max_boxes=mb)
        print('RESULT ok=%s tiles_ok=%d leaves=%d domain_boxes=%d minD>=%s wall=%.1fs'
              % (r[0], r[1], r[2], r[3], ('%.6f' % r[4]) if r[4] is not None else '--', r[6]))
        for f in r[5]:
            print('  FAILED tile', f)
