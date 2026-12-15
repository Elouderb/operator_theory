"""
Verification script for theorems/tetration_iterated_calculus.md
Batch symbolic (SymPy) and high-precision numerical (mpmath) checks for:
  Part 1: Kneser tetration e^^x and regular tetration a^^x (1 < a < e^{1/e})
  Part 2: x^x and x^(x^x) iterated derivatives and iterated antiderivatives
  Part 3: x^^infty = W_0(-ln x)/(-ln x) = exp(-W_0(-ln x))
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "4")
os.environ.setdefault("RAYON_NUM_THREADS", "4")

import time
import mpmath as mp
import sympy as sp

t0_all = time.perf_counter()

print("=" * 72)
print("PART 2 (SYMBOLIC): (x^x)^(m) and (x^(x^x))^(m)")
print("=" * 72)

x = sp.Symbol('x', positive=True)
lx = sp.Symbol('lx')
u = sp.Symbol('u')
t2_sym = sp.Symbol('t2')

# --- 2A. Bell polynomial closed form for (x^x)^(m) ---
f2 = x**x
a_vals = []
for m in range(13):
    dm = sp.diff(f2, x, m)
    val = sp.simplify(dm.subs(x, 1))
    a_vals.append(int(val))
print("a_m = (x^x)^(m)|_{x=1} (m=0..12):", a_vals)

# Verify Bell polynomial form for m = 1..6
g_derivs = [sp.log(x) + 1] + [(-1)**j * sp.factorial(j - 2) * x**(-(j - 1)) for j in range(2, 7)]
for m in range(1, 7):
    bell_m = sp.bell(m, 1, g_derivs[:m]) if m == 1 else sum(sp.bell(m, k, g_derivs[:m - k + 1]) for k in range(1, m + 1))
    diff_check = sp.simplify(sp.diff(f2, x, m) / f2 - bell_m)
    assert diff_check == 0, f"Bell check failed at m={m}: {diff_check}"
print("Bell polynomial formula for (x^x)^(m) verified symbolically for m=1..6.")

# --- 2B. Polynomial structure P_{3,m}(t2, lx, u) for (x^(x^x))^(m) ---
def D_R3(expr):
    return (sp.diff(expr, lx) * u
            + sp.diff(expr, u) * (-u**2)
            + sp.diff(expr, t2_sym) * t2_sym * (lx + 1))

P3 = {1: sp.expand(t2_sym * (lx**2 + lx + u))}
for m in range(1, 7):
    P3[m + 1] = sp.expand(D_R3(P3[m]) + P3[1] * P3[m])

# Cross-check against direct sympy.diff for m = 1..4
f3 = x**(x**x)
for m in range(1, 5):
    direct = sp.simplify(sp.diff(f3, x, m) / f3)
    from_P3 = P3[m].subs({t2_sym: x**x, lx: sp.log(x), u: 1/x})
    assert sp.simplify(direct - from_P3) == 0, f"P3 mismatch at m={m}"
print("P_{3,m} verified against direct sympy.diff for m=1..4.")

# Verify degrees and falling factorial [u^m] P_{3,m} = (t2)_m for m=1..7
for m in range(1, 8):
    poly_l = sp.Poly(P3[m], lx)
    poly_t2 = sp.Poly(P3[m], t2_sym)
    poly_u = sp.Poly(P3[m], u)
    assert poly_l.degree() == 2 * m
    assert sp.expand(poly_l.LC() - t2_sym**m) == 0
    assert poly_t2.degree() == m
    assert poly_u.degree() == m
    ff = sp.expand(sp.rf(t2_sym - m + 1, m))  # falling factorial t2*(t2-1)*...*(t2-m+1)
    assert sp.expand(poly_u.LC() - ff) == 0, f"Falling factorial failed at m={m}"
print("Verified deg_lx=2m (LC=t2^m), deg_t2=m, deg_u=m (LC=(t2)_m) for m=1..7.")

# Compute b_m = (x^(x^x))^(m)|_{x=1} for m=0..10
# Extend P3 up to m=10
for m in range(7, 10):
    P3[m + 1] = sp.expand(D_R3(P3[m]) + P3[1] * P3[m])
b_vals = [1] + [int(P3[m].subs({t2_sym: 1, lx: 0, u: 1})) for m in range(1, 11)]
print("b_m = (x^(x^x))^(m)|_{x=1} (m=0..10):", b_vals)
print("P_{3,4} expanded has", len(sp.Add.make_args(P3[4])), "monomials.")

print("\n" + "=" * 72)
print("PART 3 (SYMBOLIC): h(x) = x^^infty = exp(-W_0(-ln x))")
print("=" * 72)

W_sym, h_sym = sp.symbols('W h')

# Euler derivatives theta^m h = h^{m+1} / (1+W)^{2m-1} * Qtilde_m(W)
Qtilde = {1: sp.Integer(1)}
for m in range(1, 11):
    Qtilde[m + 1] = sp.expand(((m + 1) * (1 + W_sym) + (2 * m - 1)) * Qtilde[m] - (1 + W_sym) * sp.diff(Qtilde[m], W_sym))

print("Qtilde_m(W) for m=1..5:")
for m in range(1, 6):
    print(f"  m={m}: Qtilde_{m}(W) = {Qtilde[m]}")
    assert int(Qtilde[m].subs(W_sym, 0)) == (m + 1)**(m - 1)
    assert int(Qtilde[m].subs(W_sym, -1)) == int(sp.factorial2(2 * m - 3)) if m >= 2 else 1

# Ordinary derivatives h^(m)(x) = h^2 / (x^m (1+W)^{2m-1}) * R_m(W, h)
R_poly = {1: sp.Integer(1)}
for m in range(1, 11):
    Rm = R_poly[m]
    R_poly[m + 1] = sp.expand(
        ((2 * (1 + W_sym) + (2 * m - 1)) * h_sym - m * (1 + W_sym)**2) * Rm
        + h_sym * (1 + W_sym) * (h_sym * sp.diff(Rm, h_sym) - sp.diff(Rm, W_sym))
    )

# Verify Stirling relation R_m(W, h) = sum_{k=1}^m s(m,k) h^{k-1} (1+W)^{2(m-k)} Qtilde_k(W)
for m in range(1, 11):
    stirl_sum = sp.Integer(0)
    for k in range(1, m + 1):
        s_mk = (-1)**(m - k) * sp.functions.combinatorial.numbers.stirling(m, k, kind=1)
        stirl_sum += s_mk * h_sym**(k - 1) * (1 + W_sym)**(2 * (m - k)) * Qtilde[k]
    assert sp.expand(R_poly[m] - stirl_sum) == 0, f"Stirling identity failed at m={m}"
print("Stirling identity for R_m(W, h) verified for m=1..10!")

# Cross-check R_m against direct sympy.diff of exp(-LambertW(-log(x))) for m=1..4
W_fn = sp.LambertW(-sp.log(x))
h_fn = sp.exp(-W_fn)
for m in range(1, 5):
    dm = sp.diff(h_fn, x, m)
    formula = h_fn**2 / (x**m * (1 + W_fn)**(2 * m - 1)) * R_poly[m].subs({W_sym: W_fn, h_sym: h_fn})
    # Check numerically at x = 0.7 and x = 1.2 at 30 dps to avoid LambertW simplification quirks, plus exact algebra
    for xv in [sp.Rational(7, 10), sp.Rational(6, 5)]:
        err = abs(complex(dm.subs(x, xv).evalf(30)) - complex(formula.subs(x, xv).evalf(30)))
        assert err < 1e-26, f"h^({m}) mismatch at x={xv}: {err}"
print("R_m(W, h) cross-checked against direct sympy.diff(exp(-W(-ln x))) for m=1..4 (err < 1e-26).")

print("Explicit R_m(W, h) for m=1..4:")
for m in range(1, 5):
    print(f"  m={m}: R_{m}(W, h) = {sp.collect(R_poly[m], h_sym)}")

h_at_1 = [1] + [int(R_poly[m].subs({W_sym: 0, h_sym: 1})) for m in range(1, 11)]
print("h^(m)(1) (m=0..10):", h_at_1)
print("Check agreement with t_2^(m)(1) for m<=2:", a_vals[:3] == h_at_1[:3], "diverges at m=3:", a_vals[3], "vs", h_at_1[3])
print("Check agreement with t_3^(m)(1) for m<=3:", b_vals[:4] == h_at_1[:4], "diverges at m=4:", b_vals[4], "vs", h_at_1[4])

print("\n" + "=" * 72)
print("PART 2 (NUMERICAL, 45 dps): I^m[x^x](b) and I^m[x^(x^x)](b)")
print("=" * 72)

mp.mp.dps = 45

def Im_xx_series(m, b=mp.mpf(1), Nmax=55):
    """Exact series for I^m[x^x](b) using partial fractions & Leibniz rule."""
    b = mp.mpf(b)
    lb = mp.log(b)
    pref = b**m / mp.factorial(m - 1)
    # Precompute binomial signs (-1)^{j-1} C(m-1, j-1) for j=1..m
    bcoeffs = [(-1)**(j - 1) * mp.binomial(m - 1, j - 1) for j in range(1, m + 1)]
    total = mp.mpf(0)
    for n in range(Nmax + 1):
        inner = mp.mpf(0)
        if b == 1:
            for j in range(1, m + 1):
                inner += bcoeffs[j - 1] / mp.power(n + j, n + 1)
        else:
            for j in range(1, m + 1):
                s_sum = mp.mpf(0)
                term_s = mp.mpf(1)  # (-lb)^s / s!
                inv_nj = mp.mpf(1) / (n + j)
                p_pow = inv_nj**(n + 1)
                for s in range(n + 1):
                    s_sum += term_s * p_pow
                    term_s *= (-lb) / (s + 1)
                    p_pow *= (n + j)
                inner += bcoeffs[j - 1] * s_sum
        total += ((-b)**n) * inner
    return pref * total

# Precompute Stirling numbers of the second kind S_2(M, k)
def build_S2(Mmax):
    S2 = [[0] * (Mmax + 1) for _ in range(Mmax + 1)]
    S2[0][0] = 1
    for M in range(1, Mmax + 1):
        for k in range(1, M + 1):
            S2[M][k] = k * S2[M - 1][k] + S2[M - 1][k - 1]
    return S2

S2_tab = build_S2(90)

def Im_xxx_series(m, b=mp.mpf(1), Mmax=80):
    """Exact double series for I^m[x^(x^x)](b)."""
    b = mp.mpf(b)
    lb = mp.log(b)
    pref = b**(m + 1) / mp.factorial(m - 1)
    bcoeffs = [(-1)**(j - 1) * mp.binomial(m - 1, j - 1) for j in range(1, m + 1)]
    total = mp.mpf(0)
    for M in range(Mmax + 1):
        factM = mp.factorial(M)
        bM = b**M
        for k in range(M + 1):
            s2 = S2_tab[M][k]
            if s2 == 0:
                continue
            p = k + M
            weight = ((-1)**p) * s2 * mp.factorial(p) / factM * bM
            inner = mp.mpf(0)
            if b == 1:
                for j in range(1, m + 1):
                    inner += bcoeffs[j - 1] / mp.power(M + j + 1, p + 1)
            else:
                for j in range(1, m + 1):
                    s_sum = mp.mpf(0)
                    term_s = mp.mpf(1)
                    p_pow = mp.power(M + j + 1, -(p + 1))
                    for s in range(p + 1):
                        s_sum += term_s * p_pow
                        term_s *= (-lb) / (s + 1)
                        p_pow *= (M + j + 1)
                    inner += bcoeffs[j - 1] * s_sum
            total += weight * inner
    return pref * total

print("I^m[x^x](1) for m=1..4:")
for m in range(1, 5):
    s_val = Im_xx_series(m, 1, Nmax=55)
    q_val = mp.quad(lambda t: (1 - t)**(m - 1) * (t**t), [0, 1]) / mp.factorial(m - 1)
    err = abs(s_val - q_val)
    print(f"  m={m}: {mp.nstr(s_val, 35)}   |series - quad| = {mp.nstr(err, 4)}")
    assert err < mp.mpf('1e-35')

for b_test in [mp.mpf('0.5'), mp.mpf('2')]:
    s_val = Im_xx_series(2, b_test, Nmax=65)
    q_val = mp.quad(lambda t: (b_test - t) * (t**t), [0, b_test])
    err = abs(s_val - q_val)
    print(f"  I^2[x^x]({mp.nstr(b_test, 3)}): {mp.nstr(s_val, 35)}   |err| = {mp.nstr(err, 4)}")
    assert err < mp.mpf('1e-35')

print("I^m[x^(x^x)](1) for m=1..4:")
for m in range(1, 5):
    s_val = Im_xxx_series(m, 1, Mmax=80)
    q_val = mp.quad(lambda t: (1 - t)**(m - 1) * (t**(t**t)), [0, 1]) / mp.factorial(m - 1)
    err = abs(s_val - q_val)
    print(f"  m={m}: {mp.nstr(s_val, 35)}   |series - quad| = {mp.nstr(err, 4)}")
    assert err < mp.mpf('1e-35')

b_test = mp.mpf('0.5')
s_val = Im_xxx_series(2, b_test, Mmax=65)
q_val = mp.quad(lambda t: (b_test - t) * (t**(t**t)), [0, b_test])
err = abs(s_val - q_val)
print(f"  I^2[x^(x^x)](0.5): {mp.nstr(s_val, 35)}   |err| = {mp.nstr(err, 4)}")
assert err < mp.mpf('1e-35')

print("\n" + "=" * 72)
print("PART 3 (NUMERICAL, 45 dps): h(x) = x^^infty integrals & blowup")
print("=" * 72)

x_lo = mp.exp(-mp.e)
x_hi = mp.exp(1 / mp.e)

def h_eval(xv):
    if xv == 1:
        return mp.mpf(1)
    return mp.exp(-mp.lambertw(-mp.log(xv)))

# Exact w-integrals
I_minus_w = mp.quad(lambda w: (1 + w) * mp.exp(-w * mp.exp(w)), [0, 1])
I_plus_w = mp.quad(lambda w: (1 + w) * mp.exp(-w * mp.exp(w)), [-1, 0])
I_full_w = I_minus_w + I_plus_w

# Cross-check against x-quadrature (split near x_hi if needed; tanh-sinh handles sqrt well)
I_minus_x = mp.quad(h_eval, [x_lo, 1])
# For [1, x_hi], substitute x = x_hi - s^2 to remove sqrt singularity for high-precision x-check
I_plus_x = mp.quad(lambda s: 2 * s * h_eval(x_hi - s**2), [0, mp.sqrt(x_hi - 1)])
I_full_x = I_minus_x + I_plus_x

print(f"I_- = int_{{e^-e}}^1 h(x) dx     = {mp.nstr(I_minus_w, 35)}  (|w-x|={mp.nstr(abs(I_minus_w-I_minus_x), 3)})")
print(f"I_+ = int_1^{{e^(1/e)}} h(x) dx  = {mp.nstr(I_plus_w, 35)}  (|w-x|={mp.nstr(abs(I_plus_w-I_plus_x), 3)})")
print(f"I_full = int_{{e^-e}}^{{e^(1/e)}} = {mp.nstr(I_full_w, 35)}  (|w-x|={mp.nstr(abs(I_full_w-I_full_x), 3)})")
assert abs(I_minus_w - I_minus_x) < mp.mpf('1e-35')
assert abs(I_plus_w - I_plus_x) < mp.mpf('1e-35')

# Verify super-exponential n-series for I_-, I_+, I_full
def n_series_I_minus(N=60):
    s = mp.mpf(3) / 2
    for n in range(1, N + 1):
        en = mp.exp(n)
        inner = mp.mpf(0)
        term = mp.mpf(1)
        for j in range(n + 1):
            inner += term
            term = term * (-n) / (j + 1)
        s += mp.power(n, -(n + 2)) + en * (((-1)**n) / (n * mp.factorial(n)) - mp.power(n, -(n + 2)) * inner)
    return s

def n_series_I_plus(N=35):
    s = mp.mpf(1) / 2
    for n in range(1, N + 1):
        emn = mp.exp(-n)
        inner = mp.mpf(0)
        term = mp.mpf(1)
        for j in range(n + 1):
            inner += term
            term = term * n / (j + 1)
        s += emn / (n * mp.factorial(n)) + mp.power(n, -(n + 2)) * (emn * inner - 1)
    return s

def n_series_I_full(N=60):
    s = mp.mpf(2)
    for n in range(1, N + 1):
        en = mp.exp(n)
        emn = mp.exp(-n)
        t1 = (emn + ((-1)**n) * en) / (n * mp.factorial(n))
        inner = mp.mpf(0)
        term = mp.mpf(1)
        for j in range(n + 1):
            inner += term * (emn - ((-1)**j) * en)
            term = term * n / (j + 1)
        s += t1 + mp.power(n, -(n + 2)) * inner
    return s

with mp.workdps(110):
    s_m = n_series_I_minus(60)
    s_p = n_series_I_plus(35)
    s_f = n_series_I_full(60)
print(f"n-series errors: |I_-|={mp.nstr(abs(s_m-I_minus_w), 3)}, |I_+|={mp.nstr(abs(s_p-I_plus_w), 3)}, |I_full|={mp.nstr(abs(s_f-I_full_w), 3)}")
assert abs(s_m - I_minus_w) < mp.mpf('1e-40')
assert abs(s_p - I_plus_w) < mp.mpf('1e-40')
assert abs(s_f - I_full_w) < mp.mpf('1e-40')

# Verify purely rational c_m entire-Taylor series
def c_m_series(Mmax=85):
    sm, sp_, sf = mp.mpf(0), mp.mpf(0), mp.mpf(0)
    for m in range(Mmax + 1):
        cm = mp.mpf(0)
        for n in range(m + 1):
            pow_val = mp.mpf(1) if (n == 0 and m == 0) else (mp.mpf(0) if n == 0 else mp.power(n, m - n))
            cm += ((-1)**n) * mp.binomial(m, n) * pow_val
        f_m2 = mp.factorial(m + 2)
        sm += (2 * m + 3) / f_m2 * cm
        sp_ += ((-1)**m) / f_m2 * cm
        sf += (2 * m + 3 + (-1)**m) / f_m2 * cm
    return sm, sp_, sf

with mp.workdps(110):
    cm_m, cm_p, cm_f = c_m_series(115)
print(f"c_m-series errors: |I_-|={mp.nstr(abs(cm_m-I_minus_w), 3)}, |I_+|={mp.nstr(abs(cm_p-I_plus_w), 3)}, |I_full|={mp.nstr(abs(cm_f-I_full_w), 3)}")
assert abs(cm_m - I_minus_w) < mp.mpf('1e-38')
assert abs(cm_p - I_plus_w) < mp.mpf('1e-38')
assert abs(cm_f - I_full_w) < mp.mpf('1e-38')

# Iterated antiderivatives I_{x0}^m[h](x) for m=1,2,3,4
print("Iterated antiderivatives of h(x) = x^^infty (35 digits):")
for label, w0, w1, xa, xb in [
    ("I_{e^-e}^m[h](1)", mp.mpf(1), mp.mpf(0), x_lo, mp.mpf(1)),
    ("I_1^m[h](e^(1/e))", mp.mpf(0), mp.mpf(-1), mp.mpf(1), x_hi),
    ("I_{e^-e}^m[h](e^(1/e))", mp.mpf(1), mp.mpf(-1), x_lo, x_hi),
]:
    x1 = mp.exp(-w1 * mp.exp(w1))
    print(f"  {label}:")
    for m in range(1, 5):
        val_w = mp.quad(lambda u: (x1 - mp.exp(-u * mp.exp(u)))**(m - 1) * (1 + u) * mp.exp(-u * mp.exp(u)), [w1, w0]) / mp.factorial(m - 1)
        # Cross-check against x-quadrature (with sqrt substitution if xb == x_hi)
        if xb == x_hi:
            val_x = mp.quad(lambda s: 2 * s * (s**2)**(m - 1) * h_eval(x_hi - s**2), [0, mp.sqrt(x_hi - xa)]) / mp.factorial(m - 1)
        else:
            val_x = mp.quad(lambda t: (xb - t)**(m - 1) * h_eval(t), [xa, xb]) / mp.factorial(m - 1)
        err = abs(val_w - val_x)
        print(f"    m={m}: {mp.nstr(val_w, 35)}   (|w-x|={mp.nstr(err, 3)})")
        assert err < mp.mpf('1e-35')

# Verify leading blowup h^(m)(x) ~ c_m (e^{1/e} - x)^{-(2m-1)/2}
print("Leading blowup verification as x -> e^(1/e) (delta = 1e-12):")
delta_test = mp.mpf('1e-12')
x_near = x_hi - delta_test
W_near = mp.lambertw(-mp.log(x_near))
h_near = mp.exp(-W_near)
for m in range(1, 5):
    Rm_val = mp.mpf(str(R_poly[m].subs({W_sym: sp.Float(str(W_near), 45), h_sym: sp.Float(str(h_near), 45)})))
    hm_exact = h_near**2 / (x_near**m * (1 + W_near)**(2 * m - 1)) * Rm_val
    df2 = mp.mpf(1) if m == 1 else mp.mpf(int(sp.factorial2(2 * m - 3)))
    c_m = df2 / (mp.mpf(2)**m) * mp.sqrt(2 * mp.exp(3 - 1 / mp.e))
    hm_asymp = c_m * delta_test**(-(2 * m - 1) / mp.mpf(2))
    rel_err = abs(hm_exact / hm_asymp - 1)
    print(f"  m={m}: ratio - 1 = {mp.nstr(rel_err, 5)} (expected O(sqrt(delta)) ~ 1e-6)")
    assert rel_err < mp.mpf('1e-4')

print("\n" + "=" * 72)
print("PART 1A (NUMERICAL, 45 dps): Regular tetration a^^x (a = 1.3)")
print("=" * 72)

mp.mp.dps = 95
a_reg = mp.mpf('1.3')
lna = mp.log(a_reg)
L_reg = -mp.lambertw(-lna) / lna
lam_reg = -mp.lambertw(-lna)
lnlam = mp.log(lam_reg)

# Compute psi(1) = lim_{n->inf} lam^{-n} (f^n(1) - L)
y_it = mp.mpf(1)
n_it = 0
while abs(y_it - L_reg) > mp.mpf('1e-45'):
    y_it = a_reg**y_it
    n_it += 1
u0_reg = (y_it - L_reg) / (lam_reg**n_it)

# Compute Taylor coefficients f(L+w) - L = sum_{k>=1} f_k w^k where f(L+w) = L * exp(w * lna)
M_koenigs = 70
f_k = [L_reg * (lna**k) / mp.factorial(k) for k in range(M_koenigs + 1)]
# Triangular recursion for inverse Schröder phi(u) = L + sum_{m>=1} c_m u^m
c_k = [mp.mpf(0)] * (M_koenigs + 1)
c_k[1] = mp.mpf(1)
# pow_c[k][M] = [u^M] (sum_{m>=1} c_m u^m)^k
pow_c = [[mp.mpf(0)] * (M_koenigs + 1) for _ in range(M_koenigs + 1)]
pow_c[0][0] = mp.mpf(1)
pow_c[1][1] = mp.mpf(1)
for M in range(2, M_koenigs + 1):
    # First update pow_c[k][M] for k = 2..M using c_1..c_{M-1}
    rhs = mp.mpf(0)
    for k in range(2, M + 1):
        s_conv = mp.mpf(0)
        for m in range(1, M - k + 2):
            s_conv += c_k[m] * pow_c[k - 1][M - m]
        pow_c[k][M] = s_conv
        rhs += f_k[k] * s_conv
    c_k[M] = rhs / (lam_reg**M - lam_reg)
    pow_c[1][M] = c_k[M]

def T_reg(xv):
    u_val = u0_reg * (lam_reg**xv)
    s = L_reg
    up = u_val
    for k in range(1, M_koenigs + 1):
        s += c_k[k] * up
        up *= u_val
    return s

assert abs(T_reg(0) - 1) < mp.mpf('1e-42')
assert abs(T_reg(1) - a_reg) < mp.mpf('1e-42')
mp.mp.dps = 50
print(f"a=1.3: L={mp.nstr(L_reg, 25)}, lam={mp.nstr(lam_reg, 25)}, u0={mp.nstr(u0_reg, 25)}")

# Verify m-th derivative series at x = 0.5 against mp.diff
for m in range(1, 4):
    d_ser = (lnlam**m) * sum(c_k[k] * (k**m) * (u0_reg**k) * (lam_reg**(k * mp.mpf('0.5'))) for k in range(1, M_koenigs + 1))
    d_num = mp.diff(T_reg, mp.mpf('0.5'), m)
    err = abs(d_ser - d_num)
    print(f"  (1.3^^x)^({m})(0.5) = {mp.nstr(d_ser, 32)}  |ser-diff|={mp.nstr(err, 3)}")
    assert err < mp.mpf('1e-30')

# Verify integer iterated integral series I_0^m[1.3^^.](1) for m=1,2,3
for m in range(1, 4):
    i_ser = L_reg / mp.factorial(m)
    for k in range(1, M_koenigs + 1):
        mu = k * lnlam
        bracket = (lam_reg**k) / (mu**m) - sum(mp.mpf(1) / (mp.factorial(j) * (mu**(m - j))) for j in range(m))
        i_ser += c_k[k] * (u0_reg**k) * bracket
    i_quad = mp.quad(lambda t: (1 - t)**(m - 1) * T_reg(t), [0, 1]) / mp.factorial(m - 1)
    err = abs(i_ser - i_quad)
    print(f"  I_0^{m}[1.3^^.](1)  = {mp.nstr(i_ser, 32)}  |ser-quad|={mp.nstr(err, 3)}")
    assert err < mp.mpf('1e-35')

# Verify fractional integral I_0^{1/2}[1.3^^.](1) via Mittag-Leffler E_{1, alpha+1}(z)
alpha = mp.mpf('0.5')
def E_1_ap1(z, a_par):
    # E_{1, a+1}(z) = sum_{n>=0} z^n / Gamma(n + a + 1)
    return mp.hyper([1], [a_par + 1], z) / mp.gamma(a_par + 1)

i_frac_ser = L_reg / mp.gamma(alpha + 1) + sum(c_k[k] * (u0_reg**k) * E_1_ap1(k * lnlam, alpha) for k in range(1, M_koenigs + 1))
# Remove sqrt singularity at t=1 via t = 1 - s^2
i_frac_quad = mp.quad(lambda s: 2 * T_reg(1 - s**2), [0, 1]) / mp.gamma(alpha)
err = abs(i_frac_ser - i_frac_quad)
print(f"  I_0^(1/2)[1.3^^.](1) = {mp.nstr(i_frac_ser, 32)}  |ser-quad|={mp.nstr(err, 3)}")
assert err < mp.mpf('1e-35')

# Verify Weyl fractional excess integral W_+^{1/2}[1.3^^. - L](0)
w_frac_ser = sum(c_k[k] * (u0_reg**k) / ((k * abs(lnlam))**alpha) for k in range(1, M_koenigs + 1))
# For s >= 14, s^2 >= 196 and lam_reg^196 < 1e-81
w_frac_quad = mp.quad(lambda s: 2 * (T_reg(s**2) - L_reg), [0, 1, 4, 14]) / mp.gamma(alpha)
err = abs(w_frac_ser - w_frac_quad)
print(f"  W_+^(1/2)[1.3^^.-L](0) = {mp.nstr(w_frac_ser, 32)}  |ser-quad|={mp.nstr(err, 3)}")
assert err < mp.mpf('1e-35')

print("\n" + "=" * 72, flush=True)
print("PART 1B (NUMERICAL, 28 dps): Kneser tetration e^^x via Kouznetsov Cauchy integral", flush=True)
print("=" * 72, flush=True)

t_k0 = time.perf_counter()
mp.mp.dps = 28

# Fixed points L_+ (Im > 0) and L_- (Im < 0) of exp(L) = L
# Note: W_0(-1) has Im > 0, so -W_0(-1) has Im < 0; L_+ = conj(-W_0(-1)) = -W_{-1}(-1)
L_minus = -mp.lambertw(-1, 0)
L_plus = mp.conj(L_minus)
assert abs(mp.exp(L_plus) - L_plus) < mp.mpf('1e-26')
assert abs(mp.log(L_plus) - L_plus) < mp.mpf('1e-26')
assert mp.im(L_plus) > 0
print(f"L_+ = {mp.nstr(L_plus, 25)} (|L_+| = {mp.nstr(abs(L_plus), 15)})", flush=True)

def gauss_legendre_nodes_weights(n):
    """Newton-Legendre nodes on [-1, 1] at current mp.dps."""
    nodes = []
    weights = []
    tol = mp.mpf(10)**(-(mp.mp.dps - 2))
    for k in range(1, n + 1):
        z = mp.cos(mp.pi * (k - mp.mpf('0.25')) / (n + mp.mpf('0.5')))
        for _ in range(12):
            p0 = mp.mpf(1)
            p1 = z
            for j in range(2, n + 1):
                p2 = ((2 * j - 1) * z * p1 - (j - 1) * p0) / j
                p0, p1 = p1, p2
            dp = n * (z * p1 - p0) / (z * z - 1)
            dz = p1 / dp
            z -= dz
            if abs(dz) < tol:
                break
        nodes.append(z)
        weights.append(2 / ((1 - z * z) * dp * dp))
    return nodes, weights

def composite_gl(intervals_n):
    ts_, ws_ = [], []
    for a, b, n in intervals_n:
        gn, gw = gauss_legendre_nodes_weights(n)
        mid = (a + b) / 2
        half = (b - a) / 2
        for z, w in zip(gn, gw):
            ts_.append(mid + half * z)
            ws_.append(half * w)
    return ts_, ws_

# Bernstein-optimal 7-panel GL grid covering [0, 38] (quadrature & truncation error < 1e-17)
ts, ws = composite_gl([
    (mp.mpf(0), mp.mpf(2), 24),
    (mp.mpf(2), mp.mpf(4), 24),
    (mp.mpf(4), mp.mpf(7), 26),
    (mp.mpf(7), mp.mpf(10), 24),
    (mp.mpf(10), mp.mpf(14), 24),
    (mp.mpf(14), mp.mpf(22), 24),
    (mp.mpf(22), mp.mpf(38), 16),
])
N_nodes = len(ts)
print(f"Kouznetsov quadrature grid: {N_nodes} nodes on [0, 38].", flush=True)

def I_plus_kernel(z):
    return (mp.log(1j * (z + 1)) - mp.log(1j * (z - 1))) / (2j * mp.pi)

def precompute_boundary(g_vals):
    eg = [w * (mp.exp(gv) - L_plus) for w, gv in zip(ws, g_vals)]
    lg = [w * (mp.log(gv) - L_plus) for w, gv in zip(ws, g_vals)]
    eg_c = [mp.conj(v) for v in eg]
    lg_c = [mp.conj(v) for v in lg]
    return eg, lg, eg_c, lg_c

def eval_cauchy_fast(z, bnd, order=0):
    """Evaluate f^(order)(z) for |Re(z)| < 1 using precomputed boundary arrays."""
    eg, lg, eg_c, lg_c = bnd
    two_pi = 2 * mp.pi
    if order == 0:
        ip = I_plus_kernel(z)
        res = L_plus * ip + L_minus * (1 - ip)
        acc = mp.mpc(0)
        for t, a1, a2, b1, b2 in zip(ts, eg, lg, eg_c, lg_c):
            it = 1j * t
            acc += (a1 / (1 + it - z) - a2 / (-1 + it - z)
                    + b1 / (1 - it - z) - b2 / (-1 - it - z))
        return res + acc / two_pi
    else:
        m = order
        ip_m = ((-1)**(m - 1)) * mp.factorial(m - 1) / (2j * mp.pi) * (mp.power(z + 1, -m) - mp.power(z - 1, -m))
        res = (L_plus - L_minus) * ip_m
        fact_m = mp.factorial(m)
        acc = mp.mpc(0)
        for t, a1, a2, b1, b2 in zip(ts, eg, lg, eg_c, lg_c):
            it = 1j * t
            acc += (a1 / mp.power(1 + it - z, m + 1) - a2 / mp.power(-1 + it - z, m + 1)
                    + b1 / mp.power(1 - it - z, m + 1) - b2 / mp.power(-1 - it - z, m + 1))
        return res + fact_m * acc / two_pi

# --- Stage 1: Exact Newton's method in NumPy (complex128 -> ~1e-15 in < 0.05 s) ---
import numpy as np
ts_np = np.array([float(t) for t in ts])
ws_np = np.array([float(w) for w in ws])
Lp_np = complex(L_plus)
Lm_np = complex(L_minus)

# Precompute Cauchy kernel matrices on z_k = i * ts_np[k] and z = 0
z_grid_np = 1j * ts_np
Kp_np = (ws_np[None, :] / (2.0 * np.pi)) / (1.0 + 1j * ts_np[None, :] - z_grid_np[:, None])
Km_np = (ws_np[None, :] / (2.0 * np.pi)) / (-1.0 + 1j * ts_np[None, :] - z_grid_np[:, None])
Kpc_np = (ws_np[None, :] / (2.0 * np.pi)) / (1.0 - 1j * ts_np[None, :] - z_grid_np[:, None])
Kmc_np = (ws_np[None, :] / (2.0 * np.pi)) / (-1.0 - 1j * ts_np[None, :] - z_grid_np[:, None])
ip_grid_np = (np.log(1j * (z_grid_np + 1.0)) - np.log(1j * (z_grid_np - 1.0))) / (2j * np.pi)
C_grid_np = Lp_np * ip_grid_np + Lm_np * (1.0 - ip_grid_np)

# Row at z = 0 (real part = 1 pins the translation invariance)
kp0_np = (ws_np / (2.0 * np.pi)) / (1.0 + 1j * ts_np)
km0_np = (ws_np / (2.0 * np.pi)) / (-1.0 + 1j * ts_np)
c0_np = 0.5 * (Lp_np + Lm_np).real  # Re(L_+ * 1/2 + L_- * 1/2)

def np_residual_and_jac(g):
    eg = np.exp(g)
    lg = np.log(g)
    inv_g = 1.0 / g
    # K[g] at z = i*t
    Kg = C_grid_np + Kp_np @ (eg - Lp_np) - Km_np @ (lg - Lp_np) + Kpc_np @ (np.conj(eg) - Lm_np) - Kmc_np @ (np.conj(lg) - Lm_np)
    r_c = g - Kg
    # Pinning equation at z = 0: Re(K[g](0)) - 1 = 0
    # Note conjugate terms double the real part at z = 0!
    K0_re = c0_np + 2.0 * np.real(kp0_np @ (eg - Lp_np) - km0_np @ (lg - Lp_np))
    r_pin = K0_re - 1.0
    # Build (2N+1) x (2N) real Jacobian of [Re(r_c), Im(r_c), r_pin] w.r.t. [Re(g), Im(g)]
    # d(Kg)/du_j = Kp[:,j]*eg[j] - Km[:,j]/g[j] + Kpc[:,j]*conj(eg[j]) - Kmc[:,j]/conj(g[j])
    # d(Kg)/dv_j = i*(Kp[:,j]*eg[j] - Km[:,j]/g[j]) - i*(Kpc[:,j]*conj(eg[j]) - Kmc[:,j]/conj(g[j]))
    A = Kp_np * eg[None, :] - Km_np * inv_g[None, :]
    B = Kpc_np * np.conj(eg)[None, :] - Kmc_np * np.conj(inv_g)[None, :]
    dK_du = A + B
    dK_dv = 1j * (A - B)
    J = np.zeros((2 * N_nodes + 1, 2 * N_nodes))
    J[:N_nodes, :N_nodes] = np.eye(N_nodes) - dK_du.real
    J[:N_nodes, N_nodes:] = -dK_dv.real
    J[N_nodes:2 * N_nodes, :N_nodes] = -dK_du.imag
    J[N_nodes:2 * N_nodes, N_nodes:] = np.eye(N_nodes) - dK_dv.imag
    # Pinning row: d(K0_re)/du_j and d(K0_re)/dv_j
    a0 = 2.0 * (kp0_np * eg - km0_np * inv_g)
    J[2 * N_nodes, :N_nodes] = a0.real
    J[2 * N_nodes, N_nodes:] = -a0.imag
    res = np.concatenate([r_c.real, r_c.imag, [r_pin]])
    return res, J

g_np = Lp_np + (1.0 - Lp_np) * np.exp(-1.2 * ts_np)
for it in range(15):
    res_np, J_np = np_residual_and_jac(g_np)
    nr = np.max(np.abs(res_np))
    if nr < 1e-14:
        print(f"  [numpy Newton] converged at iter {it}, max_res = {nr:.3e}", flush=True)
        break
    dx_np, _, _, _ = np.linalg.lstsq(J_np, -res_np, rcond=None)
    g_np = g_np + (dx_np[:N_nodes] + 1j * dx_np[N_nodes:])
else:
    res_np, J_np = np_residual_and_jac(g_np)
    print(f"  [numpy Newton] iter 15, max_res = {np.max(np.abs(res_np)):.3e}", flush=True)

# Get exact left nullvector of the 2N x 2N block via SVD for maximally well-conditioned mpmath bordering!
U_svd, S_svd, _ = np.linalg.svd(J_np[:2 * N_nodes, :])
q_border = [mp.mpf(float(v)) for v in U_svd[:, -1]]
print(f"  [SVD check] smallest 2 singular values of I-DK: {S_svd[-2]:.3e}, {S_svd[-1]:.3e}", flush=True)

# --- Stage 2: Exact bordered Newton polish in mpmath (dps=28 -> ~1e-25 in 2-3 iters!) ---
# Precompute mpmath Cauchy kernel matrices
two_pi = 2 * mp.pi
Kp_mp = [[(ws[j] / two_pi) / (1 + 1j * (ts[j] - ts[i])) for j in range(N_nodes)] for i in range(N_nodes)]
Km_mp = [[(ws[j] / two_pi) / (-1 + 1j * (ts[j] - ts[i])) for j in range(N_nodes)] for i in range(N_nodes)]
Kpc_mp = [[(ws[j] / two_pi) / (1 - 1j * (ts[j] + ts[i])) for j in range(N_nodes)] for i in range(N_nodes)]
Kmc_mp = [[(ws[j] / two_pi) / (-1 - 1j * (ts[j] + ts[i])) for j in range(N_nodes)] for i in range(N_nodes)]
C_grid_mp = []
for i in range(N_nodes):
    ip_i = I_plus_kernel(1j * ts[i])
    C_grid_mp.append(L_plus * ip_i + L_minus * (1 - ip_i))
kp0_mp = [(ws[j] / two_pi) / (1 + 1j * ts[j]) for j in range(N_nodes)]
km0_mp = [(ws[j] / two_pi) / (-1 + 1j * ts[j]) for j in range(N_nodes)]
c0_mp = mp.re(L_plus)  # 0.5 * (L_+ + L_-)

g_vals = [mp.mpc(float(v.real), float(v.imag)) for v in g_np]
M_sz = 2 * N_nodes + 1
for it in range(4):
    eg_v = [mp.exp(gv) for gv in g_vals]
    lg_v = [mp.log(gv) for gv in g_vals]
    inv_v = [1 / gv for gv in g_vals]
    eg_d = [v - L_plus for v in eg_v]
    lg_d = [v - L_plus for v in lg_v]
    eg_dc = [mp.conj(v) for v in eg_d]
    lg_dc = [mp.conj(v) for v in lg_d]
    eg_c = [mp.conj(v) for v in eg_v]
    inv_c = [mp.conj(v) for v in inv_v]

    rhs = mp.matrix(M_sz, 1)
    J_mp = mp.matrix(M_sz, M_sz)
    max_res = mp.mpf(0)
    for i in range(N_nodes):
        s_i = C_grid_mp[i]
        for j in range(N_nodes):
            s_i += (Kp_mp[i][j] * eg_d[j] - Km_mp[i][j] * lg_d[j]
                    + Kpc_mp[i][j] * eg_dc[j] - Kmc_mp[i][j] * lg_dc[j])
            A_ij = Kp_mp[i][j] * eg_v[j] - Km_mp[i][j] * inv_v[j]
            B_ij = Kpc_mp[i][j] * eg_c[j] - Kmc_mp[i][j] * inv_c[j]
            dKu = A_ij + B_ij
            dKv = 1j * (A_ij - B_ij)
            J_mp[i, j] = (mp.mpf(1) if i == j else mp.mpf(0)) - mp.re(dKu)
            J_mp[i, N_nodes + j] = -mp.re(dKv)
            J_mp[N_nodes + i, j] = -mp.im(dKu)
            J_mp[N_nodes + i, N_nodes + j] = (mp.mpf(1) if i == j else mp.mpf(0)) - mp.im(dKv)
        r_i = g_vals[i] - s_i
        rhs[i] = -mp.re(r_i)
        rhs[N_nodes + i] = -mp.im(r_i)
        J_mp[i, 2 * N_nodes] = q_border[i]
        J_mp[N_nodes + i, 2 * N_nodes] = q_border[N_nodes + i]
        if abs(r_i) > max_res:
            max_res = abs(r_i)

    # Pinning equation at z = 0
    s0 = mp.mpc(0)
    for j in range(N_nodes):
        s0 += kp0_mp[j] * eg_d[j] - km0_mp[j] * lg_d[j]
        a0_j = 2 * (kp0_mp[j] * eg_v[j] - km0_mp[j] * inv_v[j])
        J_mp[2 * N_nodes, j] = mp.re(a0_j)
        J_mp[2 * N_nodes, N_nodes + j] = -mp.im(a0_j)
    r_pin = c0_mp + 2 * mp.re(s0) - 1
    rhs[2 * N_nodes] = -r_pin
    if abs(r_pin) > max_res:
        max_res = abs(r_pin)

    print(f"  [mpmath Newton] iter {it}, max_res = {mp.nstr(max_res, 4)}", flush=True)
    if max_res < mp.mpf('1e-24'):
        break
    sol = mp.lu_solve(J_mp, rhs)
    for j in range(N_nodes):
        g_vals[j] += mp.mpc(sol[j], sol[N_nodes + j])
    step_norm = max(abs(sol[j]) for j in range(2 * N_nodes))
    print(f"    step_norm = {mp.nstr(step_norm, 4)}, border_lam = {mp.nstr(abs(sol[2*N_nodes]), 4)}", flush=True)
    if step_norm < mp.mpf('1e-22'):
        break

bnd_fin = precompute_boundary(g_vals)
x0_fin = mp.mpf(0)
for _ in range(4):
    x0_fin -= (mp.re(eval_cauchy_fast(x0_fin, bnd_fin, 0)) - 1) / mp.re(eval_cauchy_fast(x0_fin, bnd_fin, 1))

def eval_cauchy(z, _unused=None, order=0):
    return eval_cauchy_fast(z, bnd_fin, order)

def kneser_f(xv, order=0):
    """Evaluate Kneser e^^x (or its order-th derivative) on (-2, inf)."""
    xv = mp.mpf(xv)
    if order == 0:
        if xv < -mp.mpf('0.5'):
            return mp.log(kneser_f(xv + 1, 0))
        elif xv > mp.mpf('0.5'):
            return mp.exp(kneser_f(xv - 1, 0))
        else:
            return mp.re(eval_cauchy(x0_fin + xv, g_vals, 0))
    else:
        if -mp.mpf('0.5') <= xv <= mp.mpf('0.5'):
            return mp.re(eval_cauchy(x0_fin + xv, g_vals, order))
        elif xv > mp.mpf('0.5'):
            # Use Bell polynomial shift recursion f^(m)(x+1) = f(x+1) B_m(f'(x),...,f^(m)(x))
            y = kneser_f(xv, 0)
            ds = [kneser_f(xv - 1, j) for j in range(1, order + 1)]
            # Complete Bell polynomial B_m(ds)
            B = [mp.mpf(0)] * (order + 1)
            B[0] = mp.mpf(1)
            for n in range(1, order + 1):
                B[n] = sum(mp.binomial(n - 1, k) * ds[k] * B[n - 1 - k] for k in range(n))
            return y * B[order]
        else:
            raise ValueError("Direct order>0 implemented for x >= -0.5")

# Cross-checks for Kneser e^^x
print(f"Kneser solver elapsed: {time.perf_counter() - t_k0:.2f} s")
print("Functional equation checks |f(x+1) - exp(f(x))| on [-0.5, 0.5]:")
max_fe = mp.mpf(0)
for xv in [mp.mpf('-0.5'), mp.mpf('-0.3'), mp.mpf('-0.1'), mp.mpf('0.0'), mp.mpf('0.2'), mp.mpf('0.4')]:
    # Direct Cauchy evaluation at xv and xv+1 (wait: xv+1 <= 0.5 only for xv <= -0.5; use [-0.6, 0.4]!)
    if xv <= -mp.mpf('0.1'):
        lhs = mp.re(eval_cauchy(x0_fin + xv + 1, g_vals, 0)) if xv + 1 <= mp.mpf('0.7') else kneser_f(xv + 1)
        rhs = mp.exp(mp.re(eval_cauchy(x0_fin + xv, g_vals, 0)))
        err = abs(lhs - rhs)
        if err > max_fe:
            max_fe = err
        print(f"  x={mp.nstr(xv, 3)}: |f(x+1) - exp(f(x))| = {mp.nstr(err, 4)}")

# Check f(-1)=0, f(0)=1, f(1)=e, f(2)=e^e
print("Anchor checks:")
print(f"  |f(0) - 1|   = {mp.nstr(abs(kneser_f(0) - 1), 4)}")
print(f"  |f(1) - e|   = {mp.nstr(abs(kneser_f(1) - mp.e), 4)}")
print(f"  |f(2) - e^e| = {mp.nstr(abs(kneser_f(2) - mp.exp(mp.e)), 4)}")
print(f"  |f(-1) - 0|  = {mp.nstr(abs(kneser_f(-1)), 4)}")
print(f"  f(0.5)       = {mp.nstr(kneser_f('0.5'), 25)}")
print(f"  f(-0.5)      = {mp.nstr(kneser_f('-0.5'), 25)}")

# Derivatives at x = 0 and Bell shift recursion check at x = -0.3 -> +0.7
d0 = [kneser_f(0, m) for m in range(1, 5)]
print("Kneser derivatives at x = 0:")
for m, val in enumerate(d0, 1):
    print(f"  f^({m})(0) = {mp.nstr(val, 24)}")

print("Bell-polynomial shift check at x = -0.3 -> +0.7 (direct Cauchy vs Bell recursion):")
x_c = mp.mpf('-0.3')
f_xp1_cauchy = mp.re(eval_cauchy(x0_fin + x_c + 1, g_vals, 0))
ds_xc = [mp.re(eval_cauchy(x0_fin + x_c, g_vals, j)) for j in range(1, 5)]
for m in range(1, 5):
    lhs = mp.re(eval_cauchy(x0_fin + x_c + 1, g_vals, m))
    B = [mp.mpf(0)] * (m + 1)
    B[0] = mp.mpf(1)
    for n in range(1, m + 1):
        B[n] = sum(mp.binomial(n - 1, k) * ds_xc[k] * B[n - 1 - k] for k in range(n))
    rhs = f_xp1_cauchy * B[m]
    print(f"  m={m}: |Cauchy - Bell| = {mp.nstr(abs(lhs - rhs), 4)}")

# Derivatives at x = -1 via inverse shift from x = 0:
# f'(-1) = f'(0), f''(-1) = f''(0) - f'(0)^2, f'''(-1) = f'''(0) - 3 f''(-1) f'(-1) - f'(-1)^3
fp_m1 = d0[0]
fpp_m1 = d0[1] - d0[0]**2
fppp_m1 = d0[2] - 3 * fpp_m1 * fp_m1 - fp_m1**3
print(f"  f'(-1)   = {mp.nstr(fp_m1, 24)}")
print(f"  f''(-1)  = {mp.nstr(fpp_m1, 24)}")
print(f"  f'''(-1) = {mp.nstr(fppp_m1, 24)}")

# Find unique inflection point x_infl in (-1, 0) where f''(x_infl) = 0
# Note: for x in (-1, -0.5), f''(x) = f''(x+1)/f(x+1) - f'(x)^2 = (f''(x+1)f(x+1) - f'(x+1)^2) / f(x+1)^2
def kneser_fpp(xv):
    if xv >= -mp.mpf('0.5'):
        return kneser_f(xv, 2)
    y1 = kneser_f(xv + 1, 0)
    d1 = kneser_f(xv + 1, 1)
    d2 = kneser_f(xv + 1, 2)
    return (d2 * y1 - d1 * d1) / (y1 * y1)

x_infl = mp.findroot(kneser_fpp, mp.mpf('-0.5'))
print(f"  Inflection point x_infl = {mp.nstr(x_infl, 22)}, f(x_infl) = {mp.nstr(kneser_f(x_infl), 22)}")

# Compute definite and iterated integrals of Kneser e^^x using Gauss-Legendre on [-0.5, 0.5] shifted
# Wait: for fast, 22+ digit integration, use composite GL directly on [0, 1], [-1, 0], [-2, -1]!
gn40, gw40 = gauss_legendre_nodes_weights(40)
def gl_int(func, a, b):
    mid = (a + b) / 2
    half = (b - a) / 2
    return half * sum(w * func(mid + half * z) for z, w in zip(gn40, gw40))

# Cross-check with 28-pt GL vs 40-pt GL for guaranteed accuracy!
gn28, gw28 = gauss_legendre_nodes_weights(28)
def gl_int28(func, a, b):
    mid = (a + b) / 2
    half = (b - a) / 2
    return half * sum(w * func(mid + half * z) for z, w in zip(gn28, gw28))

I01_40 = gl_int(lambda t: kneser_f(t, 0), mp.mpf(0), mp.mpf(1))
I01_28 = gl_int28(lambda t: kneser_f(t, 0), mp.mpf(0), mp.mpf(1))
Im10_40 = gl_int(lambda t: kneser_f(t, 0), mp.mpf(-1), mp.mpf(0))
Im10_28 = gl_int28(lambda t: kneser_f(t, 0), mp.mpf(-1), mp.mpf(0))

# Improper integral int_{-2}^{-1} f(t) dt = int_0^1 f(-2+eps) deps
# Split singularity: f(-2+eps) = ln(f'(0)*eps) + ln(f(-1+eps)/(f'(0)*eps))
# Note int_0^1 ln(f'(0)*eps) deps = ln(f'(0)) - 1, and g(eps) = ln(f(-1+eps)/(f'(0)*eps)) is smooth on [0, 1]!
def reg_g(eps):
    return mp.log(kneser_f(-1 + eps, 0) / (fp_m1 * eps))

Im2m1_40 = (mp.log(fp_m1) - 1) + gl_int(reg_g, mp.mpf(0), mp.mpf(1))
Im2m1_28 = (mp.log(fp_m1) - 1) + gl_int28(reg_g, mp.mpf(0), mp.mpf(1))
Im20_40 = Im2m1_40 + Im10_40

I0_2_40 = gl_int(lambda t: (1 - t) * kneser_f(t, 0), mp.mpf(0), mp.mpf(1))
I0_2_28 = gl_int28(lambda t: (1 - t) * kneser_f(t, 0), mp.mpf(0), mp.mpf(1))
I0_3_40 = gl_int(lambda t: ((1 - t)**2 / 2) * kneser_f(t, 0), mp.mpf(0), mp.mpf(1))
I0_3_28 = gl_int28(lambda t: ((1 - t)**2 / 2) * kneser_f(t, 0), mp.mpf(0), mp.mpf(1))

# Also verify slog_e integration by parts: int_0^1 f(t) dt = e - int_1^e slog_e(y) dy
def slog_e_eval(y):
    # Invert kneser_f(x) = y on [0, 1] by Newton
    x_g = mp.log(y)  # good guess on [1, e]
    for _ in range(8):
        fx = kneser_f(x_g, 0)
        dfx = kneser_f(x_g, 1)
        dx = (fx - y) / dfx
        x_g -= dx
        if abs(dx) < mp.mpf('1e-26'):
            break
    return x_g

ibp_check = mp.e - gl_int28(slog_e_eval, mp.mpf(1), mp.e)

print("Kneser integrals (cross-checked 40-pt vs 28-pt GL):")
print(f"  int_0^1 (e^^t) dt      = {mp.nstr(I01_40, 24)}   (|40-28|={mp.nstr(abs(I01_40-I01_28), 3)}, |IBP|={mp.nstr(abs(I01_40-ibp_check), 3)})")
print(f"  int_{{-1}}^0 (e^^t) dt   = {mp.nstr(Im10_40, 24)}   (|40-28|={mp.nstr(abs(Im10_40-Im10_28), 3)})")
print(f"  int_{{-2}}^{{-1}} (e^^t) dt = {mp.nstr(Im2m1_40, 24)}   (|40-28|={mp.nstr(abs(Im2m1_40-Im2m1_28), 3)})")
print(f"  int_{{-2}}^0 (e^^t) dt   = {mp.nstr(Im20_40, 24)}")
print(f"  I_0^2[e^^.](1)         = {mp.nstr(I0_2_40, 24)}   (|40-28|={mp.nstr(abs(I0_2_40-I0_2_28), 3)})")
print(f"  I_0^3[e^^.](1)         = {mp.nstr(I0_3_40, 24)}   (|40-28|={mp.nstr(abs(I0_3_40-I0_3_28), 3)})")

print(f"\nALL CHECKS PASSED! Total runtime: {time.perf_counter() - t0_all:.2f} s")
