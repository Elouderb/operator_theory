"""Card 8e19ac50 -- certified count of C^2 points of r |-> a[r]b at r=2 (complex_rank.md 5.4').

Second C^2 branch (Prop 5.6a): 3p^2-ps-4p+2 = 0, i.e. b^2(3a^2-a) - b(a^2+4a) + 2 = 0,
plus the transcendental condition R_v = -2(p-1)^2.  With

    P(a) = a^3 + 8a^2 - 8a + 8,   D(a) = a*P(a),   E(a) = a^2 + 4a + sqrt(D(a)),

    b_-(a) = 4 / E(a)                       (a > 0; the "rationalised" root, regular at a = 1/3)
    b_+(a) = ( (a^2+4a) + sqrt(D(a)) ) / (2a(3a-1))   (positive exactly for a > 1/3)

    g_+-(a) = (b_+-(a) - 1) ln a - ln b_+-(a) + 2( a b_+-(a) - 1 )^2 .

Analytic tails (proved in 5.4'):  g_- < 0 on (0,1/8],  g_- > 0 on [3,oo);
                                  g_+ > 0 on (1/3,2/5] and on [6,oo).
This script certifies the compact middles with arb balls and returns an enclosure of (a2,b2).
"""
import sys
from fractions import Fraction as F
from flint import arb, fmpq, ctx

PREC   = int(sys.argv[1]) if len(sys.argv) > 1 else 256
MAXDEP = int(sys.argv[2]) if len(sys.argv) > 2 else 45
ctx.prec = PREC

def Q(x):
    """exact Fraction -> exact fmpq (no rounding)."""
    x = F(x); return fmpq(x.numerator, x.denominator)

def pt(x):  return arb(Q(x))                      # rigorous enclosure of the point x

def ball(lo, hi):
    """Rigorous arb enclosure of the real interval [lo,hi] (lo,hi exact Fractions)."""
    return pt(lo).union(pt(hi))

def P(a):   return ((a + 8) * a - 8) * a + 8
def sqrtD(a): return (a * P(a)).sqrt()

def b_minus(a): return arb(4) / (a * a + 4 * a + sqrtD(a))
def b_plus(a):  return ((a * a + 4 * a) + sqrtD(a)) / (2 * a * (3 * a - 1))

def g(a, b):    return (b - 1) * a.log() - b.log() + 2 * (a * b - 1) ** 2

def gm(a): return g(a, b_minus(a))
def gp(a): return g(a, b_plus(a))

# derivatives (for the monotonicity certificate on the root window)
def dP(a):  return (3 * a + 16) * a - 8
def db_minus(a):
    s = sqrtD(a); E = a * a + 4 * a + s
    dE = 2 * a + 4 + (P(a) + a * dP(a)) / (2 * s)
    return -arb(4) * dE / (E * E)
def dg_minus(a):
    b, bp = b_minus(a), db_minus(a)
    return bp * a.log() + (b - 1) / a - bp / b + 4 * (a * b - 1) * (b + a * bp)

def positive(x): return x.lower() > 0
def negative(x): return x.upper() < 0

def certify_nonzero(f, lo, hi, want, tag, stats):
    """Adaptive bisection: certify sign(f) == want on [lo,hi]. want in {+1,-1}."""
    stack, leaves, depth_max = [(lo, hi, 0)], 0, 0
    while stack:
        l, h, d = stack.pop()
        depth_max = max(depth_max, d)
        v = f(ball(l, h))
        if (want > 0 and positive(v)) or (want < 0 and negative(v)):
            leaves += 1
            continue
        if d >= MAXDEP:
            raise AssertionError("%s: undecided on [%s,%s] (depth %d), g = %s"
                                 % (tag, float(l), float(h), d, v))
        m = (l + h) / 2
        stack.append((l, m, d + 1)); stack.append((m, h, d + 1))
    stats[tag] = (leaves, depth_max)
    return leaves, depth_max

def bisect_root(f, lo, hi, steps):
    """f(lo) < 0 < f(hi) certified; bisect to a certified enclosure of the unique root."""
    assert negative(f(pt(lo))) and positive(f(pt(hi)))
    for _ in range(steps):
        m = (lo + hi) / 2
        v = f(pt(m))
        if negative(v):   lo = m
        elif positive(v): hi = m
        else:             break          # midpoint indistinguishable from 0 at this precision
    return lo, hi

# --------------------------------------------------------------------- driver
#   root window W = [W0,W1] on the b_- branch; middles [1/8,3] and [2/5,6].
W0, W1 = F(9, 25), F(37, 100)          # [0.36, 0.37]
A1M, A0M = F(1, 8), F(3)               # b_- analytic tails: g_-<0 on (0,A1M], g_->0 on [A0M,oo)
A1P, A0P = F(2, 5), F(6)               # b_+ analytic tails: g_+>0 on (1/3,A1P] and on [A0P,oo)

def run(verbose=True, bis=110):
    stats = {}
    # --- (A) b_+ branch: g_+ > 0 on the whole compact middle [2/5, 6] -------------
    certify_nonzero(gp, A1P, A0P, +1, 'g+ on [2/5,6]', stats)
    # --- (B) b_- branch: g_- != 0 off the root window ---------------------------
    certify_nonzero(gm, A1M, W0, -1, 'g- on [1/8,0.36]', stats)
    certify_nonzero(gm, W1, A0M, +1, 'g- on [0.37,3]', stats)
    # --- (C) root window: sign change + g_-' > 0 throughout => exactly one root --
    dW = dg_minus(ball(W0, W1))
    assert positive(dW), "g_-' not certified positive on the root window: %s" % dW
    gl, gr = gm(pt(W0)), gm(pt(W1))
    assert negative(gl) and positive(gr), "no certified sign change on the root window"
    # --- (D) enclosure of (a2,b2) ------------------------------------------------
    lo, hi = bisect_root(gm, W0, W1, bis)
    A2 = ball(lo, hi); B2 = b_minus(A2)
    if verbose:
        print("precision: %d bits, max depth %d" % (PREC, MAXDEP))
        for k, (n, d) in stats.items():
            print("  certified %-20s : %5d intervals, max depth %2d" % (k, n, d))
        print("  g_-' on [%s,%s] = %s  (> 0)" % (float(W0), float(W1), dW))
        print("  g_-(%s) = %s   g_-(%s) = %s" % (float(W0), gl, float(W1), gr))
        print("  a2 in %s" % A2)
        print("  b2 in %s" % B2)
        print("  p2 in %s" % (A2 * B2))
        print("  width(a2) = %.3e   width(b2) = %.3e" % (float(hi - lo), float(B2.rad())))
    return A2, B2, stats

if __name__ == '__main__':
    import time
    t = time.time(); A2, B2, st = run()
    print("total intervals: %d" % sum(n for n, _ in st.values()))
    print("runtime: %.2f s" % (time.time() - t))
