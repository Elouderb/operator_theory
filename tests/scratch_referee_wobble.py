"""Adversarial referee scratch checks for theorems/wobble_selection.md.

Run:  /home/ethos/Math/operator_theory/.venv/bin/python tests/scratch_referee_wobble.py
"""
from mpmath import mp, mpf, sin, cos, pi, exp, log, sqrt, asin, lambertw, findroot, cosh, sinh, mpc, quad

mp.dps = 40
PI = pi


def hdr(s):
    print("\n=== " + s + " ===")


# ---------------------------------------------------------------- Prop B ----
# N(a,b) = a^b e^{eps(a) sin 2 pi b},  F = bL + eps sin 2 pi b,  L = ln a
def eps_of_L(L):
    return (L ** 2) / (100 * (1 + L ** 2))


def convexity_form(L, b):
    """F'' + F'^2 ; N convex in b  <=>  this is >= 0."""
    e = eps_of_L(L)
    return -4 * PI ** 2 * e * sin(2 * PI * b) + (L + 2 * PI * e * cos(2 * PI * b)) ** 2


hdr("Prop B: min over b of (F''+F'^2), and the normalised ratio /L^2")
worst = None
for k in range(-400, 401):
    L = mpf(k) / 50          # ln a in [-8, 8], step 0.02
    m = min(convexity_form(L, mpf(j) / 400) for j in range(400))
    if L != 0:
        r = m / L ** 2
        if worst is None or r < worst[0]:
            worst = (r, L, m)
print("min over the grid of  min_b (F''+F'^2)/L^2 :", worst[0], " at ln a =", worst[1])
print("raw min at that L:", worst[2])
# very small L (near a = 1)
for L in [mpf(10) ** (-n) for n in range(1, 9)]:
    m = min(convexity_form(L, mpf(j) / 2000) for j in range(2000))
    print(f"  L={mp.nstr(L,3):>10}  min_b(F''+F'^2) = {mp.nstr(m,8):>14}   ratio/L^2 = {mp.nstr(m/L**2,8)}")

hdr("Prop B: analytic worst case.  min_b h = min over b of (L+2 pi e c)^2 - 4 pi^2 e s")
# exact minimisation in b for a few L, by root finding on dh/db
def h_of_b(L, b):
    return convexity_form(L, b)


for L in [mpf(1) / 1000, mpf(1) / 10, mpf(1) / 2, mpf(1), mpf(2), mpf(6)]:
    m = min(h_of_b(L, mpf(j) / 4000) for j in range(4000))
    e = eps_of_L(L)
    suff = (abs(L) - 2 * PI * e) ** 2 - 4 * PI ** 2 * e
    print(f"  L={mp.nstr(L,4):>8}  eps={mp.nstr(e,4):>10}  min_b h={mp.nstr(m,6):>12}"
          f"   sufficient-condition slack (|L|-2pi eps)^2-4pi^2 eps = {mp.nstr(suff,6)}")

hdr("Prop B at a = 1 exactly:  is F convex on no interval of length > 1 ?")
L = mpf(0)
e = eps_of_L(L)
print("eps(1) =", e, "  => p(1,.) == 0, F(b) = 0 identically: F'' == 0, so F IS convex (affine)")
print("F''(b) at b=0.25:", -4 * PI ** 2 * e * sin(2 * PI * mpf(1) / 4))

# ----------------------------------------------------------- Prop A.4 ------
hdr("Prop A.4: convexity threshold of cos^{2K}(pi b)")


def p_cosK_pp(b, K, eps=mpf(1)):
    """second derivative of eps*(cos^{2K}(pi b) - 1) by exact formula"""
    c = cos(PI * b)
    s = sin(PI * b)
    if c == 0:
        return eps * (2 * K * (2 * K - 1) * PI ** 2 * mpf(0) ** (2 * K - 2) if K > 1 else 0)
    g = c ** (2 * K)
    return eps * g * PI ** 2 * (4 * K ** 2 * (s / c) ** 2 - 2 * K / c ** 2)


for K in [1, 2, 8, 200]:
    thr = asin(1 / sqrt(2 * K)) / PI
    # check sign of p'' just inside / outside the predicted convex region
    for off, tag in [(mpf(10) ** -6, "just inside [delta,1-delta]"), (-mpf(10) ** -6, "just outside")]:
        b = thr + off
        v = p_cosK_pp(b, K)
        print(f"  K={K:>4} delta_K={mp.nstr(thr,8)}  b=delta_K{'+' if off>0 else '-'}1e-6 -> p''={mp.nstr(v,6):>14}  ({tag})")
    print(f"        length of convex window = {mp.nstr(1-2*thr,10)}")

hdr("Prop A.4: monotonicity claim needs Phi(a) != 0 (eps < |Phi(a)|/(2 K pi))")
K = 8
eps = mpf(1) / 1000
maxslope = max(abs(-2 * K * PI * eps * cos(PI * mpf(j) / 4000) ** (2 * K - 1) * sin(PI * mpf(j) / 4000))
               for j in range(4000))
print("  max |p_K'| =", mp.nstr(maxslope, 8), " vs the crude bound 2 K pi eps =", mp.nstr(2 * K * PI * eps, 8))
print("  if Phi(a) = 0 then F_a = p_K is periodic non-constant -> NOT monotone.")

# ----------------------------------------------------------- Lemma C.1 -----
hdr("Lemma C.1: range of l(b) = b^{1/(b-1)}")


def ell(b):
    b = mpf(b)
    return exp(log(b) / (b - 1))


print("  l(0.999999) =", mp.nstr(ell(mpf('0.999999')), 12))
print("  l(1.000001) =", mp.nstr(ell(mpf('1.000001')), 12))
print("  e           =", mp.nstr(exp(1), 12))
print("  inf over (0,1):  l(b) > e ?   l(0.5)=", mp.nstr(ell(mpf('0.5')), 8),
      "  l(0.9)=", mp.nstr(ell(mpf('0.9')), 8), "  l(0.99)=", mp.nstr(ell(mpf('0.99')), 8))
print("  sup over (1,oo):  l(b) < e ?  l(1.01)=", mp.nstr(ell(mpf('1.01')), 8),
      "  l(2)=", mp.nstr(ell(2), 8), "  l(50)=", mp.nstr(ell(50), 8))
print("  => value e is a limit, NOT attained:  l(b)=e  <=>  ln b = b-1  <=>  b=1 (excluded).")
# solve ell(b) = e numerically to confirm no solution off b=1
f = lambda b: log(b) - (b - 1)
print("  ln b - (b-1) at b=0.5, 2, 5:", mp.nstr(f(mpf('0.5')), 6), mp.nstr(f(mpf(2)), 6), mp.nstr(f(mpf(5)), 6),
      " (all < 0, so l(b) != e for b != 1)")

# ------------------------------------------------------------ Prop C.2 -----
hdr("Prop C.2: monotonicity in b for EVERY a?   Phi_q(e_q) = 0 breaks it")
q = mpf(1) / 2


def Phi(x):
    return (1 - q) * x + q * log(x)


e_q = findroot(lambda x: Phi(x), mpf('0.5'))
print("  q = 1/2 :  e_q =", mp.nstr(e_q, 12), "  Phi_q(e_q) =", mp.nstr(Phi(e_q), 6))
print("  supp g = [0.7, 0.95]  ->  g(e_q) = 0, so F_{e_q}(b) = 0 for all b:")
print("     b -> N(e_q, b) is CONSTANT = e_q, hence not strictly monotone (fails (M)).")
print("  and this already happens for the canonical p == 0 continuation.")
print("  for a < e_q, Phi_q(a) < 0 so b -> N(a,b) is strictly DEcreasing, e.g. Phi_q(0.3) =",
      mp.nstr(Phi(mpf('0.3')), 6))

# ------------------------------------------------------------ Theorem B ----
hdr("Theorem B: threshold example(s)")
for y in [mpf(1), mpf(3), mpf(8)]:
    M = cosh(2 * PI * y)
    print(f"  sin(2 pi z): M({y}) = {mp.nstr(M,8)}   M e^(-2 pi |y|) = {mp.nstr(M*exp(-2*PI*y),8)}")
# cos 2pi b - 1 also sits at the threshold and is a legitimate wobble
g = lambda z: cos(2 * PI * z) - 1
for y in [mpf(3)]:
    M = max(abs(g(mpf(j) / 200 + 1j * y)) for j in range(200))
    print(f"  cos(2 pi z)-1: M({y}) = {mp.nstr(M,8)}  M e^(-2 pi|y|) = {mp.nstr(M*exp(-2*PI*y),8)} (also threshold)")

hdr("Theorem B(3)/(4): Fourier coefficient bound |c_n| <= M(y) e^{2 pi n y}")
def c_n(gfun, n, y, m=256):
    s = mpf(0)
    for j in range(m):
        x = mpf(j) / m
        s += gfun(mpc(x, y)) * exp(-2j * PI * n * mpc(x, y))
    return s / m


gg = lambda z: sin(2 * PI * z)
for y in [mpf(0), mpf(2), mpf(-2)]:
    print("  c_1(sin 2pi z) at y=", y, ":", mp.nstr(c_n(gg, 1, y), 8))

# ----------------------------------------------------- Szekeres quotation ---
hdr("Remark E.1: the Szekeres quotation's own example")
gg2 = lambda x: sin(2 * PI * x) / 2
dg = lambda x: PI * cos(2 * PI * x)
m = min(dg(mpf(j) / 1000) + 1 for j in range(1000))
print("  g(x) = (1/2) sin(2 pi x):  min_x (g'(x) + 1) =", mp.nstr(m, 8),
      " -> the stated condition g'+1>0 FAILS for this 'e.g.' (min = 1 - pi).")
print("  a legitimate example needs amplitude < 1/(2 pi): e.g. g = (1/(2 pi+1)) sin(2 pi x), min g'+1 =",
      mp.nstr(min(2 * PI / (2 * PI + 1) * cos(2 * PI * mpf(j) / 1000) + 1 for j in range(1000)), 8))

# --------------------------------------------- Theorem A(2) edge behaviour --
hdr("Theorem A(2): convex on [c,c+1] with a one-sided derivative = -inf at c")
print("  p convex on [c,c+1] can have p'_+(c) = -inf (e.g. -sqrt(x-c)); the proof's")
print("  'sandwich' needs p'_+(c) = p'_-(c+1) finite, which the differentiability")
print("  hypothesis at c+1 supplies via periodicity.  Consistency check:")
print("  -sqrt: difference quotient at h=1e-6:", mp.nstr(-sqrt(mpf(10) ** -6) / mpf(10) ** -6, 6))

hdr("Prop A.5: the sawtooth wobble")
frac = lambda b: b - mp.floor(b)
psaw = lambda b: (frac(b) ** 2 - frac(b))
print("  p(0.5) =", psaw(mpf('0.5')), " p(1) =", psaw(mpf(1)), " p(1.5) =", psaw(mpf('1.5')))
print("  p'(1-) =", mp.nstr((psaw(1 - mpf(10) ** -20) - psaw(1 - 2 * mpf(10) ** -20)) / mpf(10) ** -20, 6),
      " p'(1+) =", mp.nstr((psaw(1 + 2 * mpf(10) ** -20) - psaw(1 + mpf(10) ** -20)) / mpf(10) ** -20, 6))
print("  NOTE the convex window [0,1] is not inside (0,infty); use [1,2] by periodicity.")
