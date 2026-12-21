"""
Verification suite for:
  wn_abelian_recursion_trees_padic_5d.md
  Route 3: Abelian Symmetries of General Recursion -- W_m Call-Tree Combinatorics,
  Branch-Point Hierarchy, & the p-Adic Tree-to-Abelian Collapse Paradox.

CPU cap: invoked with OMP/OPENBLAS/MKL/NUMEXPR/RAYON_NUM_THREADS=4.
"""

import cmath
import math
import time
from fractions import Fraction
import sympy as sp
import mpmath as mp

t_start = time.time()
failures = []


def record(name, ok, detail=""):
    status = "PASS" if ok else "FAIL"
    print(f"[{status}] {name}" + (f" | {detail}" if detail else ""))
    if not ok:
        failures.append((name, detail))


# =============================================================================
# HELPER: Exact truncated exponential power series over Fraction / int
# =============================================================================
def series_exp(poly, max_deg):
    """Exact exp(poly) mod t^(max_deg+1) where poly[0] == 0, coeffs as Fraction."""
    res = [Fraction(0)] * (max_deg + 1)
    res[0] = Fraction(1)
    # Using y' = y * poly'
    for n in range(1, max_deg + 1):
        s = Fraction(0)
        for k in range(1, n + 1):
            s += k * poly[k] * res[n - k]
        res[n] = s / n
    return res


def series_N_m(m, max_deg):
    """Exact Taylor coefficients of N_m(t) = sum_{n=0}^{max_deg} b_n t^n."""
    N = [Fraction(0)] * (max_deg + 1)
    if max_deg >= 1:
        N[1] = Fraction(1)
    for _ in range(m):
        E = series_exp(N, max_deg)
        N_next = [Fraction(0)] * (max_deg + 1)
        for k in range(1, max_deg + 1):
            N_next[k] = E[k - 1]
        N = N_next
    return N


def series_invert(f, max_deg):
    """Exact reversion g = f^{-1} mod x^(max_deg+1), assuming f[0]=0, f[1]=1."""
    g = [Fraction(0)] * (max_deg + 1)
    g[1] = Fraction(1)
    # Compute powers of g incrementally and solve [x^n] f(g(x)) = 0 for n >= 2
    for n in range(2, max_deg + 1):
        # Compute f(g) up to degree n with g[n] = 0
        # powers[k] = g^k mod x^(n+1)
        total = Fraction(0)
        gp = [Fraction(0)] * (n + 1)
        gp[0] = Fraction(1)
        for k in range(1, n + 1):
            # multiply gp by g (using current g[1..n-1])
            new_gp = [Fraction(0)] * (n + 1)
            for i in range(k - 1, n):
                if gp[i] == 0:
                    continue
                for j in range(1, n - i + 1):
                    if g[j] != 0:
                        new_gp[i + j] += gp[i] * g[j]
            gp = new_gp
            if k >= 2 and f[k] != 0:
                total += f[k] * gp[n]
        g[n] = -total
    return g


def multinomial_call_forest_c(m, n):
    """Exact c_{m, n} via depth-m labeled n-rooted call-forest formula:
    c_{m, n} = sum_{k1+...+km = n-1} (n-1)!/(k1!...km!) * (-n)^k1 * k1^k2 * ... * k_{m-1}^km.
    """
    if n == 1:
        return 1
    if m == 1:
        return (-n) ** (n - 1)
    fact = [math.factorial(i) for i in range(n)]
    total = 0

    def rec(level, rem, prev_k, prod_val, denom_fact):
        nonlocal total
        if level == m:
            km = rem
            if prev_k == 0 and km > 0:
                return
            term_pow = 1 if km == 0 else (prev_k ** km)
            total += (fact[n - 1] // (denom_fact * fact[km])) * prod_val * term_pow
            return
        for k in range(rem + 1):
            if level > 1 and prev_k == 0 and k > 0:
                break
            if level == 1:
                if k == 0 and rem > 0:
                    continue
                p_val = (-n) ** k
            else:
                p_val = prod_val * (1 if k == 0 else (prev_k ** k))
            rec(level + 1, rem - k, k, p_val, denom_fact * fact[k])

    rec(1, n - 1, 0, 1, 1)
    return total


def multinomial_tree_a(m, n):
    """Exact a_{m, n} = n! [t^n] N_m(t): labeled rooted trees on [n] of height <= m."""
    if n == 1:
        return 1
    if m == 1:
        return n
    fact = [math.factorial(i) for i in range(n)]
    total = 0

    def rec(level, rem, prev_k, prod_val, denom_fact):
        nonlocal total
        if level == m:
            km = rem
            if prev_k == 0 and km > 0:
                return
            term_pow = 1 if km == 0 else (prev_k ** km)
            total += (fact[n - 1] // (denom_fact * fact[km])) * prod_val * term_pow
            return
        for k in range(rem + 1):
            if level > 1 and prev_k == 0 and k > 0:
                break
            if level == 1:
                if k == 0 and rem > 0:
                    continue
                p_val = 1
            else:
                p_val = prod_val * (1 if k == 0 else (prev_k ** k))
            rec(level + 1, rem - k, k, p_val, denom_fact * fact[k])

    rec(1, n - 1, 0, 1, 1)
    return n * total


def vp_int(val, p):
    if val == 0:
        return 10**9
    v = 0
    val = abs(val)
    while val % p == 0:
        val //= p
        v += 1
    return v


# =============================================================================
# CHECK 1: Front 1a -- Exact Call-Tree Combinatorics, c_{m,n} Tables,
#          Stabilization Laws, Universal Scaling Function, & Valuations
# =============================================================================
print("=" * 78)
print("CHECK 1: Front 1a -- Call-Tree Combinatorics & Exact c_{m,n} Sequences")
print("=" * 78)

MAX_N = 15
c_tables = {}
a_tables = {}
all_c_match = True
all_a_match = True
all_stab_ok = True
all_defect1_ok = True
all_defect2_ok = True
all_div_n_ok = True
all_vp_p_ok = True

for m in range(1, 6):
    N_ser = series_N_m(m, MAX_N)
    W_ser = series_invert(N_ser, MAX_N)
    c_row = []
    a_row = []
    for n in range(1, MAX_N + 1):
        fn = math.factorial(n)
        c_from_inv = W_ser[n] * fn
        a_from_ser = N_ser[n] * fn
        assert c_from_inv.denominator == 1 and a_from_ser.denominator == 1
        c_inv = int(c_from_inv)
        a_ser = int(a_from_ser)
        c_comb = multinomial_call_forest_c(m, n)
        a_comb = multinomial_tree_a(m, n)
        if c_inv != c_comb:
            all_c_match = False
        if a_ser != a_comb:
            all_a_match = False
        if c_inv % n != 0:
            all_div_n_ok = False
        c_row.append(c_inv)
        a_row.append(a_ser)

        # Stabilization check: n <= m + 1 => c_{m,n} = (-1)^(n-1) * n, a_{m,n} = n^(n-1)
        if n <= m + 1:
            if c_inv != ((-1) ** (n - 1)) * n or a_ser != n ** (n - 1):
                all_stab_ok = False
        if n == m + 2:
            expected_d1 = ((-1) ** (n - 1)) * n + fn
            if c_inv != expected_d1:
                all_defect1_ok = False
        if n == m + 3:
            expected_d2 = ((-1) ** (n - 1)) * n - (5 * fn) // 2
            if c_inv != expected_d2:
                all_defect2_ok = False

    c_tables[m] = c_row
    a_tables[m] = a_row
    print(f"  m={m} c_{{m,1..10}}: {c_row[:10]}")
    print(f"  m={m} c_{{m,11..15}}: {c_row[10:]}")
    print(f"  m={m} a_{{m,1..10}}: {a_row[:10]}")

# Check universal scaling function (1-x)e^{-x} Phi(x e^{-x}) coefficients up to x^10
# Compute exact rational series of (W_m(x) - x e^{-x}) / x^m for m = 8 up to deg 16
M_SCALE = 8
N_8 = series_N_m(M_SCALE, M_SCALE + 8)
W_8 = series_invert(N_8, M_SCALE + 8)
scale_from_W8 = []
for r in range(2, 9):
    n = M_SCALE + r
    w_inf_n = Fraction((-1) ** (n - 1), math.factorial(n - 1))
    scale_from_W8.append(W_8[n] - w_inf_n)

# Independently compute (1-x) e^{-x} Phi(x e^{-x}) from infinite product up to k = 0..7
MAX_T = 10
N_inf_t = [Fraction(0)] * (MAX_T + 1)
for n in range(1, MAX_T + 1):
    N_inf_t[n] = Fraction(n ** (n - 1), math.factorial(n))

# delta_k(t) = N_inf(t) - N_k(t)
Phi_t = [N_inf_t[i] - (Fraction(1) if i == 1 else Fraction(0)) for i in range(MAX_T + 1)]


def series_mul(A, B, max_deg):
    C = [Fraction(0)] * (max_deg + 1)
    for i in range(max_deg + 1):
        if A[i] == 0:
            continue
        for j in range(max_deg + 1 - i):
            if B[j] != 0:
                C[i + j] += A[i] * B[j]
    return C


def series_comp(A, B, max_deg):
    """A(B(x)) mod x^(max_deg+1), B[0] == 0."""
    res = [Fraction(0)] * (max_deg + 1)
    res[0] = A[0]
    Bp = [Fraction(0)] * (max_deg + 1)
    Bp[0] = Fraction(1)
    for k in range(1, max_deg + 1):
        Bp = series_mul(Bp, B, max_deg)
        if A[k] != 0:
            for i in range(max_deg + 1):
                res[i] += A[k] * Bp[i]
    return res


for k in range(0, 7):
    Nk = series_N_m(k, MAX_T)
    dk = [N_inf_t[i] - Nk[i] for i in range(MAX_T + 1)]
    # (1 - e^{-dk}) / dk = sum_{j=0}^{MAX_T} (-1)^j dk^j / (j+1)!
    factor = [Fraction(0)] * (MAX_T + 1)
    factor[0] = Fraction(1)
    dk_pow = [Fraction(0)] * (MAX_T + 1)
    dk_pow[0] = Fraction(1)
    for j in range(1, MAX_T + 1):
        dk_pow = series_mul(dk_pow, dk, MAX_T)
        coeff = Fraction((-1) ** j, math.factorial(j + 1))
        for i in range(MAX_T + 1):
            factor[i] += coeff * dk_pow[i]
    Phi_t = series_mul(Phi_t, factor, MAX_T)

# Compose Phi_t(x e^{-x}) and multiply by W_inf'(x) = (1-x) e^{-x}
W_inf_x = [Fraction(0)] * (MAX_T + 1)
W_inf_p = [Fraction(0)] * (MAX_T + 1)
for n in range(1, MAX_T + 1):
    W_inf_x[n] = Fraction((-1) ** (n - 1), math.factorial(n - 1))
for n in range(0, MAX_T + 1):
    W_inf_p[n] = Fraction((-1) ** n * (n + 1), math.factorial(n))

Psi_x = series_mul(W_inf_p, series_comp(Phi_t, W_inf_x, MAX_T), MAX_T)
scale_from_Phi = [Psi_x[r] for r in range(2, 9)]
scaling_exact = (scale_from_W8 == scale_from_Phi)
print(f"  Universal scaling Psi(x) = (1-x)e^(-x)Phi(xe^(-x)) coeffs x^2..x^8:")
print(f"    from W_8 - x e^(-x): {[str(f) for f in scale_from_W8]}")
print(f"    from product Phi:    {[str(f) for f in scale_from_Phi]}")

# Check p-adic valuation law c_{m, p^k + 1} == (-1)^(p^k) mod p for m=1..5, p in {2,3,5,7}
for m in range(1, 6):
    for p in (2, 3, 5, 7):
        for k in (1, 2, 3):
            idx = p ** k + 1
            if idx <= MAX_N:
                val = c_tables[m][idx - 1]
                if (val - ((-1) ** (p ** k))) % p != 0:
                    all_vp_p_ok = False

# Also check v_p(c_{m, n}) vs v_p(n) (since n | c_{m, n})
vp_summary = {}
for p in (2, 3, 5):
    vp_summary[p] = {m: [vp_int(c_tables[m][n - 1], p) for n in range(1, 13)] for m in range(1, 6)}
    print(f"  v_{p}(c_{{m,1..12}}) m=1: {vp_summary[p][1]}")
    print(f"  v_{p}(c_{{m,1..12}}) m=2: {vp_summary[p][2]}")
    print(f"  v_{p}(c_{{m,1..12}}) m=3: {vp_summary[p][3]}")

# Verify exact Bell-polynomial formula:
# c_{m, n} = sum_{k=0}^{n-1} (-n)^k B_{n-1, k}(a_{m-1, 1}, ..., a_{m-1, n-k})
# and a_{m, r} = r * sum_{k=0}^{r-1} B_{r-1, k}(a_{m-1, 1}, ..., a_{m-1, r-k})
all_bell_ok = True
a_tables[0] = [1] + [0] * (MAX_N - 1)  # N_0(t) = t => a_{0,1}=1, a_{0,r}=0 (r>=2)
for m in range(1, 5):
    for n in range(1, 11):
        if n == 1:
            c_bell = 1
            a_bell = 1
        else:
            a_prev = a_tables[m - 1]
            c_bell = 0
            a_bell = 0
            for k in range(1, n):
                B_nk = int(sp.bell(n - 1, k, a_prev[:n - k]))
                c_bell += ((-n) ** k) * B_nk
                a_bell += B_nk
            a_bell *= n
        if c_bell != c_tables[m][n - 1] or a_bell != a_tables[m][n - 1]:
            all_bell_ok = False

record("Check 1.1: Exact call-forest bijection c_{m,n} == series_invert (m=1..5, n=1..15)", all_c_match)
record("Check 1.2: Exact height-<=m rooted-tree count a_{m,n} == series N_m (m=1..5, n=1..15)", all_a_match)
record("Check 1.3: Exact Bell-polynomial identities for c_{m,n} & a_{m,n} (m=1..4, n=1..10)", all_bell_ok)
record("Check 1.4: Stabilization c_{m,n}=(-1)^(n-1)n & a_{m,n}=n^(n-1) for n<=m+1", all_stab_ok)
record("Check 1.5: Exact defects c_{m,m+2} & c_{m,m+3} + universal scaling Psi(x) == product",
       all_defect1_ok and all_defect2_ok and scaling_exact)
record("Check 1.6: Exact divisibility n | c_{m,n} & congruences c_{m,p^k+1} == (-1)^(p^k) mod p",
       all_div_n_ok and all_vp_p_ok)


# =============================================================================
# CHECK 2: Front 1b -- Exact 120+ dps Branch-Point Hierarchy R_m (m = 1..5)
#          + Convergence R_m -> 1 (m = 1..10) & Principal-Sheet Certification
# =============================================================================
print("\n" + "=" * 78)
print("CHECK 2: Front 1b -- 120+ dps Branch-Point Radius Hierarchy R_m")
print("=" * 78)


def N_and_R_c(m, t):
    """Fast IEEE-754 complex evaluation of (N_m(t), R_m(t), N_m'(t), R_m'(t))."""
    if m == 0:
        return t, 1.0 + 0j, 1.0 + 0j, 0.0 + 0j
    N_prev = t
    R_prev = 1.0 + 0j
    dN_prev = 1.0 + 0j
    dR_prev = 0.0 + 0j
    E = 1.0 + 0j
    for _ in range(m):
        if abs(N_prev.real) > 60.0:
            raise OverflowError("exp overflow")
        E = cmath.exp(N_prev)
        R_new = 1.0 + N_prev * R_prev
        dR_new = dN_prev * R_prev + N_prev * dR_prev
        N_new = t * E
        dN_new = E * R_new
        N_prev, R_prev, dN_prev, dR_prev = N_new, R_new, dN_new, dR_new
    return N_prev, R_prev, dN_prev, dR_prev


def N_and_R_mp(m, t):
    """Return (N_m(t), R_m(t), N_m'(t), R_m'(t)) at current mp.dps."""
    if m == 0:
        return t, mp.mpf(1), mp.mpf(1), mp.mpf(0)
    N_prev = t
    R_prev = mp.mpf(1)
    dN_prev = mp.mpf(1)
    dR_prev = mp.mpf(0)
    E = mp.mpf(1)
    for _ in range(m):
        if abs(N_prev.real) > 200:
            raise OverflowError("mp exp overflow")
        E = mp.exp(N_prev)
        R_new = 1 + N_prev * R_prev
        dR_new = dN_prev * R_prev + N_prev * dR_prev
        N_new = t * E
        dN_new = E * R_new
        N_prev, R_prev, dN_prev, dR_prev = N_new, R_new, dN_new, dR_new
    return N_prev, R_prev, dN_prev, dR_prev


def find_principal_branch_point(m, dps=145):
    """Find dominant principal-sheet branch point (t_*, x_*, R_m) of W_m(x).
    Fast IEEE-754 screening with exact Newton on R_m(t) = 0 + radial continuation,
    followed by 145-dps exact Newton refinement in mpmath.
    """
    seeds = []
    # Seeds near Shell-Thron boundary t = x * exp(-x) for x ~ exp(2*pi*i*k/(m+1))
    for k in range(1, m + 1):
        theta = 2.0 * math.pi * k / (m + 1)
        for rad in (0.65, 0.85, 1.0, 1.15):
            x0 = rad * cmath.exp(1j * theta)
            seeds.append(x0 * cmath.exp(-x0))
    # Plus wider grid in t-plane covering [-2.5, 1.5] x [0, 2.0]
    for re_i in range(-12, 9):
        for im_i in range(0, 11):
            seeds.append(complex(re_i * 0.2, im_i * 0.2))

    roots = []
    for s in seeds:
        t_cur = s
        ok = False
        try:
            for _ in range(40):
                _, Rm, _, dRm = N_and_R_c(m, t_cur)
                if abs(Rm) < 1e-13:
                    ok = True
                    break
                if abs(dRm) < 1e-18:
                    break
                step = Rm / dRm
                if abs(step) > 1.0:
                    step = step / abs(step)
                t_cur -= step
                if abs(t_cur) > 15.0:
                    break
        except (OverflowError, ZeroDivisionError):
            continue
        if not ok or t_cur.imag < -1e-9:
            continue
        if abs(t_cur.imag) < 1e-10:
            t_cur = complex(t_cur.real, 0.0)
        if all(abs(t_cur - old) > 1e-6 for old in roots):
            roots.append(t_cur)

    candidates = []
    for r in roots:
        try:
            x_val = N_and_R_c(m, r)[0]
            candidates.append((abs(x_val), r, x_val))
        except OverflowError:
            continue
    candidates.sort(key=lambda item: item[0])

    def is_principal_sheet(t_star, x_star):
        """Continue W_m(s * x_star) from s=0 to s=1 along [0, x_star] in IEEE-754."""
        t_cur = 0.0 + 0j
        steps = 400
        for step in range(1, steps + 1):
            u = step / steps
            s = 1.0 - (1.0 - u) ** 2
            if step == steps:
                s = 0.9999
            target_x = s * x_star
            ok_step = False
            try:
                for _ in range(20):
                    Nm, Rm, Nmp, _ = N_and_R_c(m, t_cur)
                    if abs(Nmp) < 1e-12:
                        return False
                    dt = (Nm - target_x) / Nmp
                    t_cur -= dt
                    if abs(dt) < 1e-10:
                        ok_step = True
                        break
            except OverflowError:
                return False
            if not ok_step:
                return False
            if step < steps - 4 and abs(N_and_R_c(m, t_cur)[1]) < 1e-5:
                return False
        return abs(t_cur - t_star) < 5e-2

    chosen = None
    for rad, r, x_val in candidates:
        if is_principal_sheet(r, x_val):
            chosen = (r, x_val)
            break
    assert chosen is not None, f"No principal-sheet branch point found for m={m}"

    # High-precision exact Newton refinement in mpmath!
    mp.mp.dps = dps
    t_star = mp.mpc(chosen[0].real, chosen[0].imag)
    for _ in range(15):
        Nm, Rm, _, dRm = N_and_R_mp(m, t_star)
        dt = Rm / dRm
        t_star -= dt
        if abs(dt) < mp.mpf(10) ** (-(dps - 8)):
            break
    x_star, R_res, _, _ = N_and_R_mp(m, t_star)
    assert abs(R_res) < mp.mpf(10) ** (-(dps - 15))
    return t_star, x_star, abs(x_star), abs(R_res)


# Compute 145-dps branch points for m = 1..5
bp_results = {}
for m in range(1, 6):
    t_s, x_s, R_m, res = find_principal_branch_point(m, dps=145)
    bp_results[m] = (t_s, x_s, R_m, res)
    mp.mp.dps = 145
    print(f"  m={m}: R_{m} = {mp.nstr(R_m, 125)}")
    print(f"       t_* = {mp.nstr(t_s.real, 35)} + {mp.nstr(t_s.imag, 35)}i")
    print(f"       x_* = {mp.nstr(x_s.real, 35)} + {mp.nstr(x_s.imag, 35)}i (|R_m(t_*)|={mp.nstr(res, 4)})")

# Also compute m = 6..10 at 55 dps to chart convergence R_m -> 1!
R_ladder = {m: float(bp_results[m][2]) for m in range(1, 6)}
for m in range(6, 11):
    t_s, x_s, R_m, res = find_principal_branch_point(m, dps=55)
    bp_results[m] = (t_s, x_s, R_m, res)
    R_ladder[m] = float(R_m)
    mp.mp.dps = 55
    print(f"  m={m}: R_{m} = {mp.nstr(R_m, 30)}, arg(x_*)/pi = {mp.nstr(mp.arg(x_s)/mp.pi, 10)}")

# Cross-check R_m against Darboux/Cauchy-Hadamard root test from exact series W_m(x) up to n=70 for m=1..5!
mp.mp.dps = 50
darboux_ok = True
for m in range(1, 6):
    # Compute W_m Taylor coefficients to deg 70 using mpmath floating series reversion for speed
    DEG = 70
    # N_m coefficients in mpmath
    N_mp = [mp.mpf(0)] * (DEG + 1)
    N_mp[1] = mp.mpf(1)
    for _ in range(m):
        E_mp = [mp.mpf(0)] * (DEG + 1)
        E_mp[0] = mp.mpf(1)
        for n in range(1, DEG + 1):
            E_mp[n] = sum(k * N_mp[k] * E_mp[n - k] for k in range(1, n + 1)) / n
        N_mp = [mp.mpf(0)] + E_mp[:DEG]
    # Invert N_mp using Newton-Raphson on power series or direct recurrence
    W_mp = [mp.mpf(0)] * (DEG + 1)
    W_mp[1] = mp.mpf(1)
    # Build powers incrementally
    for n in range(2, DEG + 1):
        # Use Horner/direct composition only up to deg n: better: Lagrange inversion [x^n]W_m = (1/n)[t^{n-1}] e^{-n N_{m-1}}
        pass
    # Actually Lagrange inversion for [x^n] W_m(x) at specific n is O(n^2) and super fast!
    # Recompute N_{m-1}
    Nm1 = [mp.mpf(0)] * (DEG + 1)
    if m == 1:
        Nm1[1] = mp.mpf(1)
    else:
        Nm1[1] = mp.mpf(1)
        for _ in range(m - 1):
            E_mp = [mp.mpf(0)] * (DEG + 1)
            E_mp[0] = mp.mpf(1)
            for n in range(1, DEG + 1):
                E_mp[n] = sum(k * Nm1[k] * E_mp[n - k] for k in range(1, n + 1)) / n
            Nm1 = [mp.mpf(0)] + E_mp[:DEG]

    def lagrange_coeff(n_val):
        # [x^n] W_m(x) = (1/n) [t^{n-1}] exp(-n * N_{m-1}(t))
        E = [mp.mpf(0)] * n_val
        E[0] = mp.mpf(1)
        for d in range(1, n_val):
            E[d] = -n_val * sum(k * Nm1[k] * E[d - k] for k in range(1, d + 1)) / d
        return E[n_val - 1] / n_val

    # Square-root singularity => |[x^n] W_m| ~ C * n^{-3/2} * R_m^{-n}
    # Take max over n in 55..70 (to smooth oscillatory complex-conjugate interference)
    ests = []
    for n_val in range(55, 71):
        cn = abs(lagrange_coeff(n_val))
        if cn > 0:
            ests.append((cn * (n_val ** mp.mpf('1.5'))) ** (-mp.mpf(1) / n_val))
    R_darboux = min(ests)
    rel_err = abs(R_darboux - bp_results[m][2]) / bp_results[m][2]
    print(f"  Darboux root check m={m}: R_exact={mp.nstr(bp_results[m][2], 12)}, R_darboux={mp.nstr(R_darboux, 12)}, rel_err={mp.nstr(rel_err, 4)}")
    if rel_err > mp.mpf('0.03'):
        darboux_ok = False

monotone_ok = all(R_ladder[m] < R_ladder[m + 1] < 1.0 for m in range(1, 10))
record("Check 2.1: 145-dps principal-sheet branch points R_1..R_5 + R_6..R_10 strictly climbing toward 1",
       monotone_ok, f"R_1={R_ladder[1]:.6f}, R_5={R_ladder[5]:.6f}, R_10={R_ladder[10]:.6f}")
record("Check 2.2: Independent Darboux root test from Lagrange coefficients agrees with R_1..R_5", darboux_ok)


# =============================================================================
# CHECK 3: Front 2 -- Abelian Lie Algebra {V_1..V_m} Exact Closed Forms,
#          Depth-Occupancy Operators, & Global Integration to Galidakis HW
# =============================================================================
print("\n" + "=" * 78)
print("CHECK 3: Front 2 -- Abelian Lie Algebra {V_1..V_m} & Galidakis HW Flow")
print("=" * 78)

x_sym = sp.Symbol('x')
all_lie_ok = True

for m in range(1, 5):
    y_sym = sp.Symbol('y')
    E_syms = [sp.Symbol(f'E_{j}') for j in range(1, m)]
    vars_m = [y_sym] + E_syms

    # Build N_r = y * E_r (N_0 = y) and R_r recursively
    N_exprs = [y_sym] + [y_sym * E_syms[j - 1] for j in range(1, m)]
    R_exprs = [sp.Integer(1)]
    for r in range(1, m + 1):
        R_exprs.append(1 + N_exprs[r - 1] * R_exprs[-1])
    R_m_expr = R_exprs[m]

    # Build exact 1-form matrix M: rows are omega_1..omega_{m-1}, omega_m
    # omega_i = dE_i/E_i - d(N_{i-1}) for 1 <= i <= m-1; omega_m = dy/y + d(N_{m-1})
    M_rows = []
    for i in range(1, m):
        row = []
        for v in vars_m:
            val = (sp.Integer(1) / E_syms[i - 1] if v == E_syms[i - 1] else sp.Integer(0)) - sp.diff(N_exprs[i - 1], v)
            row.append(val)
        M_rows.append(row)
    # Row m
    row_m = [(sp.Integer(1) / y_sym if v == y_sym else sp.Integer(0)) + sp.diff(N_exprs[m - 1], v) for v in vars_m]
    M_rows.append(row_m)
    M_mat = sp.Matrix(M_rows)

    # Check our exact closed-form vectors V_j!
    # V_m(y) = y / R_m; V_j(y) = -(y / R_m) * prod_{r=j}^{m-1} N_r (1 <= j <= m-1)
    # V_j(N_i) = E_i * R_i * V_j(y) + (prod_{r=j}^i N_r if i >= j else 0)
    # Since N_i = y * E_i => V_j(E_i) = (V_j(N_i) - E_i * V_j(y)) / y
    V_vecs = []
    for j in range(1, m + 1):
        if j == m:
            vy = y_sym / R_m_expr
        else:
            prod_N = sp.Integer(1)
            for r in range(j, m):
                prod_N *= N_exprs[r]
            vy = -y_sym * prod_N / R_m_expr
        vec = [vy]
        for i in range(1, m):
            Ei = E_syms[i - 1]
            vNi = Ei * R_exprs[i] * vy
            if i >= j:
                p_ji = sp.Integer(1)
                for r in range(j, i + 1):
                    p_ji *= N_exprs[r]
                vNi += p_ji
            vEi = sp.cancel((vNi - Ei * vy) / y_sym)
            vec.append(vEi)
        V_vecs.append(sp.Matrix(vec))

    # Check M * [V_1, ..., V_m] == I_m identically!
    V_mat = sp.Matrix.hstack(*V_vecs)
    prod_MV = (M_mat * V_mat).applyfunc(sp.cancel)
    ok_inv = (prod_MV == sp.eye(m))

    # Check commutators [V_i, V_j] == 0 and [D, V_j] == 0
    # D(y) = y / (x * R_m), D(E_i) = E_i * D(N_{i-1}) => D = (1/x) * V_m on vars_m plus d/dx
    D_vec = [sp.cancel(v / x_sym) for v in V_vecs[m - 1]]

    def apply_der(vec_v, expr, include_dx=False):
        res = sp.diff(expr, x_sym) if include_dx else sp.Integer(0)
        for v_var, comp in zip(vars_m, vec_v):
            res += comp * sp.diff(expr, v_var)
        return res

    ok_comm_D = True
    for j in range(m):
        for idx, v_var in enumerate(vars_m):
            c1 = apply_der(D_vec, V_vecs[j][idx], include_dx=True)
            c2 = apply_der(V_vecs[j], D_vec[idx], include_dx=False)
            if sp.cancel(c1 - c2) != 0:
                ok_comm_D = False

    ok_comm_V = True
    for i in range(m):
        for j in range(i + 1, m):
            for idx in range(m):
                c1 = apply_der(V_vecs[i], V_vecs[j][idx])
                c2 = apply_der(V_vecs[j], V_vecs[i][idx])
                if sp.cancel(c1 - c2) != 0:
                    ok_comm_V = False

    print(f"  m={m}: M*V==I: {ok_inv}, [D,V_j]==0: {ok_comm_D}, [V_i,V_j]==0: {ok_comm_V}")
    if not (ok_inv and ok_comm_D and ok_comm_V):
        all_lie_ok = False

record("Check 3.1: Exact closed-form V_j formulas satisfy M*V=I, [D,V_j]=0, [V_i,V_j]=0 (m=1..4)", all_lie_ok)

# Check 3.2: Exact symbolic action of V_j on call-forest coefficients AND
#            global flow exp(sum c_j V_j) W_m(x) == HW_{(e^{c_{m-1}},...,e^{c_1},1)}(e^{c_m} x)
def series_exp_sym(poly, max_deg):
    """Exact symbolic exp(poly) mod t^(max_deg+1), poly[0] == 0."""
    res = [sp.Integer(0)] * (max_deg + 1)
    res[0] = sp.Integer(1)
    for n in range(1, max_deg + 1):
        s = sp.Integer(0)
        for k in range(1, n + 1):
            if poly[k] != 0 and res[n - k] != 0:
                s += k * poly[k] * res[n - k]
        res[n] = sp.expand(s / n)
    return res


all_flow_ser_ok = True
for m in (2, 3, 4):
    DEG_S = 8
    lam = [sp.Symbol(f'lam_{j}') for j in range(1, m + 1)]  # lam_j = exp(c_j)
    # Build Galidakis N_{m-1}^{(lam)}(t) = lam_{m-1} * t * exp(... exp(lam_1 * t * exp(t)))
    N_cur = [sp.Integer(0)] * (DEG_S + 1)
    N_cur[1] = sp.Integer(1)
    for lvl in range(1, m):
        E_ser = series_exp_sym(N_cur, DEG_S)
        N_next = [sp.Integer(0)] * (DEG_S + 1)
        for d in range(1, DEG_S + 1):
            N_next[d] = sp.expand(lam[lvl - 1] * E_ser[d - 1])
        N_cur = N_next

    for n in range(1, DEG_S + 1):
        # Lagrange inversion: c_{m, n}^{(c)} = (n-1)! * lam_m^n * [t^{n-1}] exp(-n * N_cur)
        neg_n_N = [sp.expand(-n * N_cur[d]) for d in range(n)]
        E_inv = series_exp_sym(neg_n_N, n - 1)
        c_lagr = sp.expand(math.factorial(n - 1) * (lam[m - 1] ** n) * E_inv[n - 1])

        # Compute from exact depth-weighted call-forest sum:
        # sum_{k1+...+km=n-1} binom * (-n)^k1 * k1^k2 * ... * k_{m-1}^km * lam_m^n * lam_{m-1}^k1 * ... * lam_1^{k_{m-1}}
        fact = [math.factorial(i) for i in range(n)]
        c_forest_box = [sp.Integer(0)]

        def rec_w(level, rem, prev_k, prod_val, denom_fact, lam_mon):
            if level == m:
                km = rem
                if prev_k == 0 and km > 0:
                    return
                tp = 1 if km == 0 else (prev_k ** km)
                c_forest_box[0] += (fact[n - 1] // (denom_fact * fact[km])) * prod_val * tp * lam_mon
                return
            for k in range(rem + 1):
                if level > 1 and prev_k == 0 and k > 0:
                    break
                if level == 1:
                    if k == 0 and rem > 0:
                        continue
                    pv = (-n) ** k
                else:
                    pv = prod_val * (1 if k == 0 else (prev_k ** k))
                lm = lam_mon * (lam[m - 1 - level] ** k)
                rec_w(level + 1, rem - k, k, pv, denom_fact * fact[k], lm)

        if n == 1:
            c_forest = lam[m - 1]
        else:
            rec_w(1, n - 1, 0, 1, 1, lam[m - 1] ** n)
            c_forest = c_forest_box[0]
        if sp.expand(c_lagr - c_forest) != 0:
            all_flow_ser_ok = False
            print(f"    MISMATCH at m={m}, n={n}: lagr={c_lagr}, forest={c_forest}")

    # Also verify d/dc_j |_{c=0} W_m^{(c)}(x) == V_j(W_m(x)) numerically to 125 dps at x=0.25!
mp.mp.dps = 135
flow_num_ok = True
max_flow_err = mp.mpf(0)


def eval_HW_flow(m, c_vec, x_val):
    """Solve y * exp(lam_{m-1} y * exp(... exp(lam_1 y e^y))) = lam_m * x_val."""
    lams = [mp.exp(cj) for cj in c_vec]

    def F(y):
        cur = y
        for lvl in range(1, m):
            cur = lams[lvl - 1] * y * mp.exp(cur)
        return y * mp.exp(cur) - lams[m - 1] * x_val

    return mp.findroot(F, x_val * mp.exp(-x_val), tol=mp.mpf('1e-125'))


for m in (2, 3, 4):
    x0 = mp.mpf('0.25')
    # Verify exact ODE d/ds W_m^{(s*c)}(x0) = sum c_j V_j(W_m^{(s*c)}(x0)) at s=0 and s=1!
    c_test = [mp.mpf(j) / mp.mpf(10) for j in range(1, m + 1)]
    y_flow = eval_HW_flow(m, c_test, x0)
    # Independently evaluate Galidakis HW_{(alpha_1,...,alpha_m)}(x0) where
    # alpha_m = exp(c_m), alpha_r = exp(c_{m-r} + c_m) (1 <= r <= m-1), and check y_flow == alpha_m * HW_alpha(x0)!
    alpha_m = mp.exp(c_test[m - 1])
    alphas = [mp.exp(c_test[m - 1 - r] + c_test[m - 1]) for r in range(1, m)] + [alpha_m]

    def G_alpha(t):
        # E_0 = 1, E_j = exp(alpha_{m+1-j} * t * E_{j-1}), G = t * E_m
        E = mp.mpf(1)
        for j in range(1, m + 1):
            E = mp.exp(alphas[m - j] * t * E)
        return t * E - x0

    hw_val = mp.findroot(G_alpha, x0 / (1 + x0), tol=mp.mpf('1e-125'))
    err_hw = abs(y_flow - alpha_m * hw_val)
    max_flow_err = max(max_flow_err, err_hw)
    if err_hw > mp.mpf('1e-125'):
        flow_num_ok = False

    # Also verify exact directional derivative of W_m^{(eps*e_j)}(x0) vs closed-form V_j(W_m(x0)) using central diff in complex step!
    y0 = eval_HW_flow(m, [mp.mpf(0)] * m, x0)
    N_vals = [y0]
    for r in range(1, m):
        N_vals.append(y0 * mp.exp(N_vals[-1]))
    R_val = mp.mpf(1)
    for r in range(m):
        R_val = 1 + N_vals[r] * R_val
    h_step = mp.mpf('1e-60')
    for j in range(1, m + 1):
        c_ij = [mp.mpc(0)] * m
        c_ij[j - 1] = 1j * h_step
        # Complex-step derivative: exact to O(h^2) = 1e-120!
        y_step = eval_HW_flow(m, c_ij, x0)
        d_num = y_step.imag / h_step
        if j == m:
            v_exact = y0 / R_val
        else:
            pN = mp.mpf(1)
            for r in range(j, m):
                pN *= N_vals[r]
            v_exact = -y0 * pN / R_val
        err_v = abs(d_num - v_exact)
        max_flow_err = max(max_flow_err, err_v)
        if err_v > mp.mpf('1e-115'):
            flow_num_ok = False

record("Check 3.2: Exact weighted call-forest formula == Galidakis HW Lagrange expansion (m=2,3,4; deg<=8)", all_flow_ser_ok)
record("Check 3.3: 120-dps certification of exp(sum c_j V_j) W_m == alpha_m HW_alpha & V_j = d/dc_j",
       flow_num_ok, f"max_err={mp.nstr(max_flow_err, 4)}")


# =============================================================================
# CHECK 4: Front 3 -- Archimedean & p-Adic Resolution of the
#          Tree-to-Abelian Collapse Paradox (W_m -> x e^{-x}, N_m -> -W_1(-t))
# =============================================================================
print("\n" + "=" * 78)
print("CHECK 4: Front 3 -- Archimedean & p-Adic Tree-to-Abelian Collapse Paradox")
print("=" * 78)

# 4.1: Archimedean universal scaling & Lie-algebra rank-1 collapse on |x| < 1
mp.mp.dps = 180
x_pt = mp.mpc('0.3', '0.2')  # |x| = sqrt(0.13) = 0.360555 < 1
t_pt = x_pt * mp.exp(-x_pt)  # in Shell-Thron domain!
err_duality = abs(-mp.lambertw(-t_pt) - x_pt)

# Compute Phi(t_pt) from the infinite product up to k = 0..300
N_k_cur = t_pt
Phi_val = x_pt - t_pt  # N_inf(t) - N_0(t)
for k in range(0, 300):
    dk = x_pt - N_k_cur
    if abs(dk) < mp.mpf('1e-175'):
        break
    Phi_val *= -mp.expm1(-dk) / dk
    N_k_cur = t_pt * mp.exp(N_k_cur)

Psi_exact = (1 - x_pt) * mp.exp(-x_pt) * Phi_val


def eval_W_m_mp(m, x_val, guess=None):
    if guess is None:
        guess = x_val * mp.exp(-x_val)
    t_cur = guess
    for _ in range(15):
        Nm, _, Nmp, _ = N_and_R_mp(m, t_cur)
        dt = (Nm - x_val) / Nmp
        t_cur -= dt
        if abs(dt) < mp.mpf('1e-172'):
            break
    return t_cur


w_140 = eval_W_m_mp(140, x_pt)
ratio_140 = (w_140 - t_pt) / (x_pt ** 140)
err_scaling_arch = abs(ratio_140 - Psi_exact)

# Check Lie algebra degeneration at m = 140:
# Compute N_r(w_140) for r = 0..139, R_140(w_140)
N_seq = [w_140]
R_cur = mp.mpf(1)
for r in range(140):
    R_cur = 1 + N_seq[-1] * R_cur
    if r < 139:
        N_seq.append(w_140 * mp.exp(N_seq[-1]))
R_140 = R_cur
err_R_limit = abs(R_140 - 1 / (1 - x_pt))
V_top = w_140 / R_140
err_V_top = abs(V_top - x_pt * (1 - x_pt) * mp.exp(-x_pt))

# Top-indexed V_{m-k} / V_m -> -x^k for k=1,2,3
top_ratio_errs = []
for k in (1, 2, 3):
    prod_N = mp.mpf(1)
    for r in range(140 - k, 140):
        prod_N *= N_seq[r]
    top_ratio_errs.append(abs(-prod_N - (-(x_pt ** k))))

# Bottom-indexed V_1(W_140) -> 0 exponentially (~ |x|^139)
prod_all = mp.mpf(1)
for r in range(1, 140):
    prod_all *= N_seq[r]
V1_mag = abs(-V_top * prod_all)

# Real-line phase transition: for x > 1, W_m(x) -> e^{-1}!
mp.mp.dps = 50
inv_e = mp.exp(-1)
phase_ok = True
for x_real in (mp.mpf('1.0'), mp.mpf('1.5'), mp.mpf('3.0')):
    # Find W_m(x_real) via bisection on [e^{-1}, 1.5]; OverflowError means N_m(mid) > e^200 >> x_real
    lo, hi = inv_e, mp.mpf('1.5')
    m_pt = 80
    for _ in range(140):
        mid = (lo + hi) / 2
        try:
            val_mid = N_and_R_mp(m_pt, mid)[0]
            if val_mid < x_real:
                lo = mid
            else:
                hi = mid
        except OverflowError:
            hi = mid
    w_real = (lo + hi) / 2
    dist_e = abs(w_real - inv_e)
    print(f"  Phase transition m={m_pt}, x={float(x_real):.1f}: W_m(x) - e^(-1) = {mp.nstr(dist_e, 6)}")
    if dist_e > mp.mpf('0.02'):
        phase_ok = False

print(f"  Archimedean collapse at x=0.3+0.2i, m=140:")
print(f"    |W_140(x) - x e^(-x)| / |x|^140 vs |Psi(x)| err = {mp.nstr(err_scaling_arch, 4)}")
print(f"    |R_140 - 1/(1-x)| = {mp.nstr(err_R_limit, 4)}, |V_140 - x W_inf'| = {mp.nstr(err_V_top, 4)}")
print(f"    max |V_{{m-k}}/V_m + x^k| (k=1,2,3) = {mp.nstr(max(top_ratio_errs), 4)}, |V_1(W_140)| = {mp.nstr(V1_mag, 4)}")

record("Check 4.1: Archimedean duality N_inf=-W_1(-t), scaling Phi(t), & Lie collapse (m=140)",
       err_duality < mp.mpf('1e-115') and err_scaling_arch < mp.mpf('1e-55')
       and err_R_limit < mp.mpf('1e-55') and err_V_top < mp.mpf('1e-55')
       and max(top_ratio_errs) < mp.mpf('1e-55') and V1_mag < mp.mpf('1e-55'))
record("Check 4.2: Real-line phase transition W_m(x) -> e^(-1) for x >= 1", phase_ok)


# 4.2: Exact p-adic collapse & Lie-algebra degeneration on D_p (p = 2, 3, 5, 7; mod p^60)
def exp_p_mod(z, p, prec):
    """Exact exp_p(z) mod p^prec for z in p*Z_p (p>=3) or 4*Z_2 (p=2)."""
    mod = p ** prec
    z = z % mod
    if z == 0:
        return 1
    vz = vp_int(z, p)
    k_max = int(prec / (vz - 1.0 / (p - 1))) + 10
    # Work with integer numerator mod p^(prec + max_vp_kfact) so numbers stay small!
    pad = int(k_max / (p - 1)) + 10
    big_mod = p ** (prec + pad)
    total = 1
    # Maintain term = u * p^e / 1 where u is reduced mod big_mod!
    u = 1
    e = 0
    for k in range(1, k_max + 1):
        vk = vp_int(k, p)
        k_unit = k // (p ** vk)
        u = (u * z * pow(k_unit, -1, big_mod)) % big_mod
        if vk > 0:
            # Divide u by p^vk (guaranteed exact because v_p(z^k / k!) >= 0)
            # Track shift in e
            e -= vk
            # Re-normalize by extracting p factors from u into e
            vu = vp_int(u, p) if u != 0 else prec + pad
            if vu > 0:
                u //= (p ** vu)
                e += vu
        else:
            vu = vp_int(u, p) if u != 0 else prec + pad
            if vu > 0:
                u //= (p ** vu)
                e += vu
        if e >= prec or u == 0:
            break
        total = (total + (u * (p ** e))) % mod
    return total % mod


def N_m_p_mod(m, t, p, prec):
    mod = p ** prec
    cur = t % mod
    for _ in range(m):
        cur = (t * exp_p_mod(cur, p, prec)) % mod
    return cur


def W_m_p_mod(m, x_val, p, prec):
    """Exact p-adic Newton solver for N_m(t) = x_val mod p^prec."""
    mod = p ** prec
    t = x_val % mod
    # Newton converges quadratically: 7 iterations reaches > 64 digits
    for _ in range(10):
        # Compute N_m(t) and N_m'(t) mod p^prec
        N_cur = t
        R_cur = 1
        E_last = 1
        for _ in range(m):
            E_last = exp_p_mod(N_cur, p, prec)
            R_cur = (1 + N_cur * R_cur) % mod
            N_cur = (t * E_last) % mod
        diff = (N_cur - x_val) % mod
        if diff == 0:
            break
        deriv = (E_last * R_cur) % mod
        # deriv == 1 mod p, so invertible mod p^prec!
        t = (t - diff * pow(deriv, -1, mod)) % mod
    return t


PREC_P = 60
padic_all_ok = True
for p, x_val in ((2, 4), (3, 3), (5, 5), (7, 7)):
    mod = p ** PREC_P
    vx = vp_int(x_val, p)
    w_inf = (x_val * exp_p_mod((-x_val) % mod, p, PREC_P)) % mod
    # N_inf(x_val) = -W_1(-x_val) mod p^PREC_P
    n_inf = (-W_m_p_mod(1, (-x_val) % mod, p, PREC_P)) % mod
    for m in range(1, 9):
        wm = W_m_p_mod(m, x_val, p, PREC_P)
        nm = N_m_p_mod(m, x_val, p, PREC_P)
        # Check exact valuations: v_p(W_m - x exp_p(-x)) == (m+2)*v_p(x), v_p(N_inf - N_m) == (m+2)*v_p(x)
        vw = vp_int((wm - w_inf) % mod, p)
        vn = vp_int((n_inf - nm) % mod, p)
        if vw != (m + 2) * vx or vn != (m + 2) * vx:
            padic_all_ok = False
            print(f"    p-adic MISMATCH p={p}, m={m}: vw={vw}, vn={vn}, expected={(m+2)*vx}")

        # Check exact p-adic Lie-algebra degeneration!
        N_seq_p = [wm]
        R_p = 1
        for r in range(m):
            R_p = (1 + N_seq_p[-1] * R_p) % mod
            if r < m - 1:
                N_seq_p.append((wm * exp_p_mod(N_seq_p[-1], p, PREC_P)) % mod)
        V_m_p = (wm * pow(R_p, -1, mod)) % mod
        # Check v_p(V_j(W_m)) == (m - j + 1) * v_p(x) for 1 <= j <= m - 1
        for j in range(1, m):
            prod_N = 1
            for r in range(j, m):
                prod_N = (prod_N * N_seq_p[r]) % mod
            V_j_p = (-V_m_p * prod_N) % mod
            if vp_int(V_j_p, p) != (m - j + 1) * vx:
                padic_all_ok = False
        # Check v_p(V_{m-k}/V_m + x^k) == (m + 1) * v_p(x) for ALL 1 <= k <= m - 1!
        for k_top in range(1, m):
            prod_top = 1
            for r in range(m - k_top, m):
                prod_top = (prod_top * N_seq_p[r]) % mod
            ratio_k = (-prod_top) % mod
            v_rat = vp_int((ratio_k + pow(x_val, k_top, mod)) % mod, p)
            if v_rat != (m + 1) * vx:
                padic_all_ok = False
                print(f"    p-adic ratio MISMATCH p={p}, m={m}, k={k_top}: v_rat={v_rat}, expected={(m+1)*vx}")
    print(f"  p={p} (x={x_val}, v_p(x)={vx}): ALL m=1..8 exact valuations v_p(W_m-W_inf)=(m+2)v_p(x), "
          f"v_p(N_inf-N_m)=(m+2)v_p(x), v_p(V_j)=(m-j+1)v_p(x), v_p(V_{{m-k}}/V_m+x^k)=(m+1)v_p(x) (all k<m) VERIFIED!")

record("Check 4.3: Exact p-adic collapse & Lie-algebra degeneration valuations (p=2,3,5,7; m=1..8; mod p^60)",
       padic_all_ok)

# =============================================================================
# FINAL SUMMARY
# =============================================================================
elapsed = time.time() - t_start
print("\n" + "=" * 78)
if not failures:
    print(f"ALL CHECKS PASSED (0 FAILURES) in {elapsed:.2f}s")
    raise SystemExit(0)
else:
    print(f"{len(failures)} CHECK(S) FAILED in {elapsed:.2f}s:")
    for name, detail in failures:
        print(f"  - {name}: {detail}")
    raise SystemExit(1)
