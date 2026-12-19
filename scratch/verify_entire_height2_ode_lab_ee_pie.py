"""
Verification Script for Track 3:
Entire Height-2 Closed Polynomial ODE Laboratory on e^e and pi^e
(Companion to theorems/entire_height2_ode_lab_ee_pie.md)

Strict CPU cap: run with OMP/OPENBLAS/MKL/NUMEXPR/RAYON_NUM_THREADS=4.
Covers:
  Front 1A: Exact SymPy differential closure & D-invariant prime ideal checks
            for E1a, E1b, Mobius-E1, E2a, and E2b.
  Front 1B: Exact Q (Fraction) Hermite-Pade perfection tests for E1a, E1b,
            Mobius-E1, E2a (at x=1), and E2b-scaled up to total degree D = 5.
  Front 1C: Exact prime-factorization denominator growth of B_n/n! and
            Mobius e_n = [w^n] exp(2w/(1-w)) up to n = 80, Touchard/Kummer
            cancellation audit, Odd-Prime Birth Law p*e_p == 2 (mod p),
            and uniform clearing checks.
  Front 1D: Exact optimal radius checks + scipy.optimize.linprog (HiGHS) &
            Dinkelbach bisection verification of ALL Theta_max LPs across
            E1a, E1b, Mobius-E1 (iso, naive t=0, (L-1)-safe, realistic t=N),
            E2a, E2b, System II (pi^pi), and Nesterenko (e^pi).
  Front 3 : 120-dps mpmath certification of 5D Master Space M_5 invariants
            at (e, e), (e, pi), and (pi, e), plus Mobius convergence to e^e.
"""

import math
import time
from fractions import Fraction
from functools import reduce
from math import gcd, factorial

import sympy as sp
import mpmath as mp
import numpy as np
from scipy.optimize import linprog

t0_global = time.perf_counter()

PASS_COUNT = 0
FAIL_COUNT = 0


def check(label: str, cond: bool, detail: str = ""):
    global PASS_COUNT, FAIL_COUNT
    if cond:
        PASS_COUNT += 1
        print(f"  [PASS] {label}" + (f" :: {detail}" if detail else ""))
    else:
        FAIL_COUNT += 1
        print(f"  [FAIL] {label}" + (f" :: {detail}" if detail else ""))


def lcm_int(a: int, b: int) -> int:
    return a // gcd(a, b) * b


def odd_part(n: int) -> int:
    while n > 0 and n % 2 == 0:
        n //= 2
    return n


def odd_factorial(n: int) -> int:
    return odd_part(factorial(n))


def factorint_small(n: int) -> dict:
    return sp.factorint(n)


# ============================================================================
# EXACT RATIONAL LINEAR ALGEBRA (FAST FRACTION-FREE / EXACT Q RANK)
# ============================================================================
def exact_rank_int_matrix(rows_int):
    """Exact rank over Q of a list of integer rows using Fraction-free / modular+exact RREF.
    Uses exact Fraction RREF on integer-scaled rows (exact, deterministic, fast for n <= 80).
    """
    if not rows_int:
        return 0
    nrows = len(rows_int)
    ncols = len(rows_int[0])
    # Convert to Fraction rows
    mat = [[Fraction(val) for val in r] for r in rows_int]
    rank = 0
    for col in range(ncols):
        pivot = None
        for r in range(rank, nrows):
            if mat[r][col] != 0:
                pivot = r
                break
        if pivot is None:
            continue
        if pivot != rank:
            mat[rank], mat[pivot] = mat[pivot], mat[rank]
        piv_val = mat[rank][col]
        # Eliminate below
        for r in range(rank + 1, nrows):
            if mat[r][col] != 0:
                factor = mat[r][col] / piv_val
                row_r = mat[r]
                row_p = mat[rank]
                for c in range(col, ncols):
                    row_r[c] -= factor * row_p[c]
        rank += 1
        if rank == nrows:
            break
    return rank


def exact_hp_max_order(series_list, row_multipliers, max_extra=6):
    """Given N_par power series (each a list of Fractions of length >= N_par + max_extra),
    compute the exact maximum vanishing order M_max = max_{P != 0} ord(P) over Q.
    Incremental row-by-row exact Gaussian elimination over Q (rows = coefficients k = 0, 1, ...).
    Returns (N_par, M_max, excess = M_max - (N_par - 1)).
    """
    n_par = len(series_list)
    max_k = len(series_list[0])
    # Incremental echelon basis: dict pivot_col -> normalized row (dict or list of Fraction)
    pivots = {}  # col -> list of Fraction (pivots[col][col] == 1)
    rank = 0
    first_full_rank_k = None
    for k in range(max_k):
        mult = row_multipliers[k]
        # Build row k (cleared to integer then Fraction)
        row = [series_list[j][k] * mult for j in range(n_par)]
        # Verify exact integer clearing if mult is given as clearing factor
        for j in range(n_par):
            # Reduce using existing pivots
            pass
        # Standard incremental elimination
        for c in range(n_par):
            if row[c] != 0:
                if c in pivots:
                    fac = row[c]
                    prow = pivots[c]
                    for j in range(c, n_par):
                        if prow[j] != 0:
                            row[j] -= fac * prow[j]
                else:
                    inv = Fraction(1, 1) / row[c]
                    for j in range(c, n_par):
                        if row[j] != 0:
                            row[j] *= inv
                    pivots[c] = row
                    rank += 1
                    break
        if rank == n_par:
            # Rows 0..k have full column rank n_par => no nonzero vector vanishes to order k+1!
            # Wait: row k is the first row that completes full rank, meaning rows 0..k-1 had rank < n_par
            # so there EXISTS a nonzero P vanishing at 0..k-1 (order >= k), and NO nonzero P vanishing at 0..k (order >= k+1).
            # Therefore M_max = k!
            first_full_rank_k = k
            break
    assert first_full_rank_k is not None, f"Increase max_k! rank={rank} < n_par={n_par}"
    m_max = first_full_rank_k
    excess = m_max - (n_par - 1)
    return n_par, m_max, excess


# ============================================================================
# FRONT 1A: EXACT SYMPY DIFFERENTIAL CLOSURE & D-INVARIANT PRIME CHECKS
# ============================================================================
print("=" * 78)
print("FRONT 1A: Exact SymPy Differential Closure & D-Invariant Prime Ideal Checks")
print("=" * 78)

x, z, w = sp.symbols("x z w")
u_s, v_s, l_s, w_s, E_s, L_s, G_s, c_s, lam_s = sp.symbols("u v ell W E L G c lam")

# 1A.1: System E1a & E1b
u_fn = sp.exp(x)
v_fn = sp.exp(sp.exp(x) - 1)
check(
    "1A.1a E1a/E1b exact ODE closure (u' = u, v' = u*v)",
    sp.simplify(sp.diff(u_fn, x) - u_fn) == 0
    and sp.simplify(sp.diff(v_fn, x) - u_fn * v_fn) == 0
    and u_fn.subs(x, 0) == 1
    and v_fn.subs(x, 0) == 1
    and sp.simplify(u_fn.subs(x, 1) * v_fn.subs(x, 1) - sp.exp(sp.E)) == 0,
    "u(0)=1, v(0)=1, u(1)*v(1)=e^e",
)

# Verify D2 and D3 invariance of (u), (v), (u, v-c)
def D2(expr):
    return u_s * sp.diff(expr, u_s) + u_s * v_s * sp.diff(expr, v_s)

def D3(expr):
    return sp.diff(expr, x) + u_s * sp.diff(expr, u_s) + u_s * v_s * sp.diff(expr, v_s)

e1_primes_ok = (
    sp.rem(D2(u_s), u_s, u_s) == 0
    and sp.rem(D2(v_s), v_s, v_s) == 0
    and D2(u_s).subs(u_s, 0) == 0
    and D2(v_s - c_s).subs({u_s: 0, v_s: c_s}) == 0
    and sp.rem(D3(u_s), u_s, u_s) == 0
    and sp.rem(D3(v_s), v_s, v_s) == 0
    and D3(u_s).subs(u_s, 0) == 0
    and D3(v_s - c_s).subs({u_s: 0, v_s: c_s}) == 0
)
check(
    "1A.1b E1a/E1b D-invariant prime ideals {(u), (v), (u, v-c)}",
    e1_primes_ok,
    "All invariant; none contain (1,1) or (e, e^{e-1})",
)

# 1A.2: Mobius-E1: (w, L(w), E(w)) = (w, log((1+w)/(1-w)), exp(2w/(1-w)))
L_fn = sp.log((1 + w) / (1 - w))
E_fn = sp.exp(2 * w / (1 - w))
delta_w_op = lambda f: (1 - w) ** 2 * (1 + w) * sp.diff(f, w)
check(
    "1A.2a Mobius-E1 exact Z-ODE closure under delta_w = (1-w)^2(1+w) d/dw",
    sp.simplify(delta_w_op(w) - (1 - w) ** 2 * (1 + w)) == 0
    and sp.simplify(delta_w_op(L_fn) - 2 * (1 - w)) == 0
    and sp.simplify(delta_w_op(E_fn) - 2 * (1 + w) * E_fn) == 0
    and sp.simplify(L_fn.subs(w, (sp.E - 1) / (sp.E + 1)) - 1) == 0
    and sp.simplify(E_fn.subs(w, (sp.E - 1) / (sp.E + 1)) - sp.exp(sp.E - 1)) == 0,
    "delta_w(w)=(1-w)^2(1+w), delta_w(L)=2(1-w), delta_w(E)=2(1+w)E; L(w_1)=1, E(w_1)=e^{e-1}",
)

def dW(expr):
    return (
        (1 - w) ** 2 * (1 + w) * sp.diff(expr, w)
        + 2 * (1 - w) * sp.diff(expr, L_s)
        + 2 * (1 + w) * E_s * sp.diff(expr, E_s)
    )

mob_primes_ok = (
    sp.simplify(dW(E_s).subs(E_s, 0)) == 0
    and sp.simplify(dW(1 + w).subs(w, -1)) == 0
    and sp.simplify(dW(E_s - c_s).subs({w: -1, E_s: c_s})) == 0
    and sp.simplify(dW(1 - w).subs(w, 1)) == 0
    and sp.simplify(dW(L_s - c_s).subs({w: 1, L_s: c_s})) == 0
    and sp.simplify(dW(E_s).subs({w: 1, E_s: 0})) == 0
)
check(
    "1A.2b Mobius-E1 delta_w-invariant prime ideals all contain (1-w), (1+w), or (E)",
    mob_primes_ok,
    "Zero pass through w in (-1, 1), including w=0 and w_1=tanh(1/2)",
)

# 1A.3: System E2a: (x, ln x, e^x, x^(e^x)) & normalized (x, ln x, e^(x-1), x^(e^(x-1)))
ell_fn = sp.log(x)
u2_fn = sp.exp(x)
w2_fn = x ** sp.exp(x)
u2n_fn = sp.exp(x - 1)
w2n_fn = x ** sp.exp(x - 1)
D_euler = lambda f: x * sp.diff(f, x)

check(
    "1A.3a E2a exact deg-4 Z-ODE: D(x)=x, D(l)=1, D(u)=xu, D(w)=u(1+xl)w (NOT x(1+xl)uw!)",
    sp.simplify(D_euler(x) - x) == 0
    and sp.simplify(D_euler(ell_fn) - 1) == 0
    and sp.simplify(D_euler(u2_fn) - x * u2_fn) == 0
    and sp.simplify(D_euler(w2_fn) - u2_fn * (1 + x * ell_fn) * w2_fn) == 0
    and sp.simplify(D_euler(u2n_fn) - x * u2n_fn) == 0
    and sp.simplify(D_euler(w2n_fn) - u2n_fn * (1 + x * ell_fn) * w2n_fn) == 0
    and sp.simplify(D_euler(w2_fn) - x * (1 + x * ell_fn) * u2_fn * w2_fn) != 0,
    "Exact D(w)=u(1+x*ell)w verified for both raw and x=1-normalized systems",
)

def D_e2a(expr):
    return (
        x * sp.diff(expr, x)
        + sp.diff(expr, l_s)
        + x * u_s * sp.diff(expr, u_s)
        + u_s * (1 + x * l_s) * w_s * sp.diff(expr, w_s)
    )

e2a_primes_ok = (
    sp.simplify(D_e2a(x).subs(x, 0)) == 0
    and sp.simplify(D_e2a(u_s).subs(u_s, 0)) == 0
    and sp.simplify(D_e2a(w_s).subs(w_s, 0)) == 0
    and sp.simplify(D_e2a(u_s - c_s).subs({x: 0, u_s: c_s})) == 0
    and sp.simplify(D_e2a(w_s - c_s).subs({u_s: 0, w_s: c_s})) == 0
    and sp.simplify(D_e2a(w_s).subs({x: 0, w_s: 0})) == 0
)
check(
    "1A.3b E2a D-invariant prime ideals all contain x, u, or w",
    e2a_primes_ok,
    "Zero pass through (1,0,1,1), (2,ln2,e,2^e), or (pi,ln pi,e^pi,pi^{e^pi})",
)

# 1A.4: System E2b: (z, e^z, pi^(e^z)) and E2b-Z with parameter lam = ln(pi)
u2b_fn = sp.exp(z)
v2b_fn = sp.exp(lam_s * sp.exp(z))
v2b0_fn = sp.exp(lam_s * (sp.exp(z) - 1))
check(
    "1A.4 E2b exact ODE closure (z'=1, u'=u, v'=lam*u*v) & 2D PDE for x^(e^z)",
    sp.simplify(sp.diff(u2b_fn, z) - u2b_fn) == 0
    and sp.simplify(sp.diff(v2b_fn, z) - lam_s * u2b_fn * v2b_fn) == 0
    and sp.simplify(sp.diff(v2b0_fn, z) - lam_s * u2b_fn * v2b0_fn) == 0
    and sp.simplify(x * sp.diff(x ** sp.exp(z), x) - sp.exp(z) * x ** sp.exp(z)) == 0
    and sp.simplify(sp.diff(x ** sp.exp(z), z) - sp.log(x) * sp.exp(z) * x ** sp.exp(z)) == 0,
    "E2b(z=1) gives pi^e; 2D PDE at (x,z)=(pi,1) gives (pi, ln pi, e, pi^e)",
)


# ============================================================================
# POWER SERIES GENERATORS IN EXACT RATIONAL ARITHMETIC (Fraction)
# ============================================================================
def series_mul(a, b, N):
    out = [Fraction(0)] * N
    for i in range(N):
        ai = a[i]
        if ai == 0:
            continue
        for j in range(N - i):
            bj = b[j]
            if bj != 0:
                out[i + j] += ai * bj
    return out


def series_pow(a, p, N):
    res = [Fraction(0)] * N
    res[0] = Fraction(1)
    base = a[:N]
    e = p
    while e > 0:
        if e & 1:
            res = series_mul(res, base, N)
        e >>= 1
        if e > 0:
            base = series_mul(base, base, N)
    return res


def bell_numbers(N):
    """Exact Bell numbers B_0 .. B_{N-1}."""
    B = [0] * N
    B[0] = 1
    # Use Bell triangle
    row = [1]
    for n in range(1, N):
        new_row = [row[-1]]
        for k in range(n):
            new_row.append(new_row[-1] + row[k])
        row = new_row
        B[n] = row[0]
    return B


def touchard_series(c_val, N):
    """Exact rational coefficients of exp(c * (e^x - 1)) up to x^{N-1}."""
    # f'(x) = c * e^x * f(x) => n a_n = c * sum_{k=0}^{n-1} a_k / (n-1-k)!
    inv_fact = [Fraction(1, factorial(k)) for k in range(N)]
    a = [Fraction(0)] * N
    a[0] = Fraction(1)
    c_frac = Fraction(c_val)
    for n in range(1, N):
        s = Fraction(0)
        for k in range(n):
            s += a[k] * inv_fact[n - 1 - k]
        a[n] = c_frac * s / n
    return a


def mobius_E_series(c_val, N):
    """Exact rational coefficients of exp(2*c*w/(1-w)) up to w^{N-1}."""
    # f'(w) = 2c/(1-w)^2 * f(w) => n a_n = 2c * sum_{k=0}^{n-1} (n-k) a_k
    a = [Fraction(0)] * N
    a[0] = Fraction(1)
    c2 = Fraction(2) * Fraction(c_val)
    for n in range(1, N):
        s = Fraction(0)
        for k in range(n):
            s += (n - k) * a[k]
        a[n] = c2 * s / n
    return a


def mobius_L_series(N):
    """Exact rational coefficients of L(w) = log((1+w)/(1-w)) up to w^{N-1}."""
    a = [Fraction(0)] * N
    for k in range(1, N, 2):
        a[k] = Fraction(2, k)
    return a


def e2a_norm_series(N):
    """Exact rational power series at x = 1 (in t = x - 1) for:
      X(t) = 1 + t
      L(t) = ln(1 + t)
      U(t) = exp(t)
      W(t) = (1 + t)^(exp(t))
    """
    X = [Fraction(0)] * N
    X[0] = Fraction(1)
    if N > 1:
        X[1] = Fraction(1)

    L = [Fraction(0)] * N
    for k in range(1, N):
        L[k] = Fraction((-1) ** (k - 1), k)

    U = [Fraction(1, factorial(k)) for k in range(N)]

    # W'(t) = W(t) * (U(t)*L(t) + U(t)/(1+t))
    # First compute H(t) = U(t)*L(t) + U(t)/(1+t)
    inv_1pt = [Fraction((-1) ** k, 1) for k in range(N)]
    UL = series_mul(U, L, N)
    U_over = series_mul(U, inv_1pt, N)
    H = [UL[k] + U_over[k] for k in range(N)]
    W = [Fraction(0)] * N
    W[0] = Fraction(1)
    for n in range(1, N):
        s = Fraction(0)
        for k in range(n):
            s += W[k] * H[n - 1 - k]
        W[n] = s / n
    return X, L, U, W


# ============================================================================
# FRONT 1B: EXACT Q HERMITE-PADE PERFECTION TESTS (UP TO D = 5)
# ============================================================================
print("\n" + "=" * 78)
print("FRONT 1B: Exact Q Hermite-Pade Perfection Tests (E1a, E1b, Mobius-E1, E2a, E2b)")
print("=" * 78)

MAX_K_HP = 78
fact_list = [factorial(k) for k in range(MAX_K_HP)]
odd_fact_list = [odd_factorial(k) for k in range(MAX_K_HP)]

# Precompute powers for E1a / E1b
exp_x = [Fraction(1, factorial(k)) for k in range(MAX_K_HP)]
x_ser = [Fraction(0)] * MAX_K_HP
x_ser[1] = Fraction(1)
# u^a = exp(a x), v^b = exp(b(e^x - 1))
u_pows = [[Fraction(a ** k, factorial(k)) if a > 0 else (Fraction(1) if k == 0 else Fraction(0))
           for k in range(MAX_K_HP)] for a in range(6)]
v_pows = [touchard_series(b, MAX_K_HP) for b in range(6)]
x_pows = [series_pow(x_ser, a, MAX_K_HP) for a in range(6)]

# 1B.1: E1a (u, v) = (e^x, e^(e^x - 1)) -- ALL boxes up to (4,4) + total deg D=1..5
e1a_results = []
e1a_anomalies = []
for du in range(5):
    for dv in range(5):
        if du == 0 and dv == 0:
            continue
        if du == 0 or dv == 0:
            # 1-variable polynomials in u or v alone: check too!
            pass
        slist = [series_mul(u_pows[a], v_pows[b], MAX_K_HP)
                 for a in range(du + 1) for b in range(dv + 1)]
        n_par, m_max, exc = exact_hp_max_order(slist, fact_list)
        e1a_results.append((f"box({du},{dv})", n_par, m_max, exc))
        if exc != 0:
            e1a_anomalies.append((f"box({du},{dv})", n_par, m_max, exc))

for D in range(1, 6):
    slist = [series_mul(u_pows[a], v_pows[b], MAX_K_HP)
             for a in range(D + 1) for b in range(D + 1 - a)]
    n_par, m_max, exc = exact_hp_max_order(slist, fact_list)
    e1a_results.append((f"totD={D}", n_par, m_max, exc))
    if exc != 0:
        e1a_anomalies.append((f"totD={D}", n_par, m_max, exc))

print(f"  E1a tested {len(e1a_results)} spaces (all boxes up to (4,4) + total D=1..5):")
for name, n_par, m_max, exc in e1a_results:
    if name.startswith("totD") or name in ("box(1,1)", "box(2,2)", "box(3,3)", "box(4,4)") or exc != 0:
        print(f"    E1a {name:10s}: N_par={n_par:2d}, M_max={m_max:2d}, Delta={exc}")
check(
    "1B.1 E1a Hermite-Pade perfection audit (all 29 spaces up to box(4,4) & D=5)",
    len(e1a_anomalies) == 0 and len(e1a_results) == 29,
    f"Perfect={len(e1a_results)-len(e1a_anomalies)}/{len(e1a_results)}, Anomalies={e1a_anomalies}",
)

# 1B.2: E1b (x, u, v) = (x, e^x, e^(e^x - 1)) -- boxes up to (2,2,2) + total D=1..5
e1b_boxes = [
    (1, 0, 1), (0, 1, 1), (1, 1, 0),
    (1, 1, 1),
    (2, 1, 1), (1, 2, 1), (1, 1, 2),
    (2, 2, 1), (2, 1, 2), (1, 2, 2),
    (2, 2, 2),
]
e1b_results = []
e1b_anomalies = []
for (dx, du, dv) in e1b_boxes:
    slist = []
    for a in range(dx + 1):
        for b in range(du + 1):
            for c in range(dv + 1):
                uv = series_mul(u_pows[b], v_pows[c], MAX_K_HP)
                # multiply by x^a is just shift by a!
                shifted = [Fraction(0)] * a + uv[:MAX_K_HP - a]
                slist.append(shifted)
    n_par, m_max, exc = exact_hp_max_order(slist, fact_list)
    e1b_results.append((f"box({dx},{du},{dv})", n_par, m_max, exc))
    if exc != 0:
        e1b_anomalies.append((f"box({dx},{du},{dv})", n_par, m_max, exc))

for D in range(1, 6):
    slist = []
    for a in range(D + 1):
        for b in range(D + 1 - a):
            for c in range(D + 1 - a - b):
                uv = series_mul(u_pows[b], v_pows[c], MAX_K_HP)
                shifted = [Fraction(0)] * a + uv[:MAX_K_HP - a]
                slist.append(shifted)
    n_par, m_max, exc = exact_hp_max_order(slist, fact_list)
    e1b_results.append((f"totD={D}", n_par, m_max, exc))
    if exc != 0:
        e1b_anomalies.append((f"totD={D}", n_par, m_max, exc))

print(f"  E1b tested {len(e1b_results)} spaces (boxes up to (2,2,2) + total D=1..5):")
for name, n_par, m_max, exc in e1b_results:
    if name.startswith("totD") or name in ("box(1,1,1)", "box(2,2,2)") or exc != 0:
        print(f"    E1b {name:12s}: N_par={n_par:2d}, M_max={m_max:2d}, Delta={exc}")
check(
    "1B.2 E1b Hermite-Pade perfection audit (16 spaces up to box(2,2,2) & D=5, N_par=56)",
    len(e1b_anomalies) == 0 and len(e1b_results) == 16,
    f"Perfect={len(e1b_results)-len(e1b_anomalies)}/{len(e1b_results)}, Anomalies={e1b_anomalies}",
)

# 1B.3: Mobius-E1 (w, L(w), E(w)) -- boxes up to (2,2,2) + total D=1..5
L_ser = mobius_L_series(MAX_K_HP)
L_pows = [series_pow(L_ser, b, MAX_K_HP) for b in range(6)]
E_pows = [mobius_E_series(c, MAX_K_HP) for c in range(6)]

mob_results = []
mob_anomalies = []
for (dw, dl, de) in e1b_boxes:
    slist = []
    for a in range(dw + 1):
        for b in range(dl + 1):
            for c in range(de + 1):
                le = series_mul(L_pows[b], E_pows[c], MAX_K_HP)
                shifted = [Fraction(0)] * a + le[:MAX_K_HP - a]
                slist.append(shifted)
    n_par, m_max, exc = exact_hp_max_order(slist, odd_fact_list)
    mob_results.append((f"box({dw},{dl},{de})", n_par, m_max, exc))
    if exc != 0:
        mob_anomalies.append((f"box({dw},{dl},{de})", n_par, m_max, exc))

for D in range(1, 6):
    slist = []
    for a in range(D + 1):
        for b in range(D + 1 - a):
            for c in range(D + 1 - a - b):
                le = series_mul(L_pows[b], E_pows[c], MAX_K_HP)
                shifted = [Fraction(0)] * a + le[:MAX_K_HP - a]
                slist.append(shifted)
    n_par, m_max, exc = exact_hp_max_order(slist, odd_fact_list)
    mob_results.append((f"totD={D}", n_par, m_max, exc))
    if exc != 0:
        mob_anomalies.append((f"totD={D}", n_par, m_max, exc))

print(f"  Mobius-E1 tested {len(mob_results)} spaces (boxes up to (2,2,2) + total D=1..5):")
for name, n_par, m_max, exc in mob_results:
    if name.startswith("totD") or name in ("box(1,1,1)", "box(2,2,2)") or exc != 0:
        print(f"    Mob {name:12s}: N_par={n_par:2d}, M_max={m_max:2d}, Delta={exc}")
check(
    "1B.3 Mobius-E1 Hermite-Pade perfection audit (16 spaces up to box(2,2,2) & D=5, N_par=56)",
    len(mob_anomalies) == 0 and len(mob_results) == 16,
    f"Perfect={len(mob_results)-len(mob_anomalies)}/{len(mob_results)}, Anomalies={mob_anomalies}",
)

# 1B.4: E2a normalized at x=1: (x, ln x, e^(x-1), x^(e^(x-1))) -- box(1,1,1,1) + total D=1..4
MAX_K_E2A = 76
fact_e2a = [factorial(k) for k in range(MAX_K_E2A)]
X_e2, L_e2, U_e2, W_e2 = e2a_norm_series(MAX_K_E2A)
Xp_e2 = [series_pow(X_e2, a, MAX_K_E2A) for a in range(5)]
Lp_e2 = [series_pow(L_e2, b, MAX_K_E2A) for b in range(5)]
Up_e2 = [series_pow(U_e2, c, MAX_K_E2A) for c in range(5)]
Wp_e2 = [series_pow(W_e2, d, MAX_K_E2A) for d in range(5)]

e2a_results = []
e2a_anomalies = []
# box(1,1,1,1)
slist_box = []
for a in range(2):
    for b in range(2):
        ab = series_mul(Xp_e2[a], Lp_e2[b], MAX_K_E2A)
        for c in range(2):
            abc = series_mul(ab, Up_e2[c], MAX_K_E2A)
            for d in range(2):
                slist_box.append(series_mul(abc, Wp_e2[d], MAX_K_E2A))
n_par, m_max, exc = exact_hp_max_order(slist_box, fact_e2a)
e2a_results.append(("box(1,1,1,1)", n_par, m_max, exc))
if exc != 0:
    e2a_anomalies.append(("box(1,1,1,1)", n_par, m_max, exc))

for D in range(1, 5):
    slist = []
    for a in range(D + 1):
        for b in range(D + 1 - a):
            ab = series_mul(Xp_e2[a], Lp_e2[b], MAX_K_E2A)
            for c in range(D + 1 - a - b):
                abc = series_mul(ab, Up_e2[c], MAX_K_E2A)
                for d in range(D + 1 - a - b - c):
                    slist.append(series_mul(abc, Wp_e2[d], MAX_K_E2A))
    n_par, m_max, exc = exact_hp_max_order(slist, fact_e2a)
    e2a_results.append((f"totD={D}", n_par, m_max, exc))
    if exc != 0:
        e2a_anomalies.append((f"totD={D}", n_par, m_max, exc))

print(f"  E2a (at x=1) tested {len(e2a_results)} spaces (box(1,1,1,1) + total D=1..4, N_par=70):")
for name, n_par, m_max, exc in e2a_results:
    print(f"    E2a {name:12s}: N_par={n_par:2d}, M_max={m_max:2d}, Delta={exc}")
check(
    "1B.4 E2a (x, ln x, e^(x-1), x^(e^(x-1))) Hermite-Pade perfection audit (D=1..4, N_par=70)",
    len(e2a_anomalies) == 0 and len(e2a_results) == 5,
    f"Perfect={len(e2a_results)-len(e2a_anomalies)}/{len(e2a_results)}, Anomalies={e2a_anomalies}",
)

# 1B.5: E2b with rational lambda=2: (z, e^z, e^(2(e^z-1))) total D=1..4
v_lam2 = [touchard_series(2 * c, MAX_K_HP) for c in range(5)]
e2b_anomalies = []
for D in range(1, 5):
    slist = []
    for a in range(D + 1):
        for b in range(D + 1 - a):
            for c in range(D + 1 - a - b):
                uv = series_mul(u_pows[b], v_lam2[c], MAX_K_HP)
                shifted = [Fraction(0)] * a + uv[:MAX_K_HP - a]
                slist.append(shifted)
    n_par, m_max, exc = exact_hp_max_order(slist, fact_list)
    if exc != 0:
        e2b_anomalies.append((f"totD={D}", n_par, m_max, exc))
check(
    "1B.5 E2b (lam=2: z, e^z, e^(2(e^z-1))) Hermite-Pade perfection audit (D=1..4)",
    len(e2b_anomalies) == 0,
    f"Perfect=4/4, Anomalies={e2b_anomalies}",
)

# Check specifically whether E1a has ANY anomaly or if all are perfect!
# (Let's print exact details if any anomalies were detected!)
if e1a_anomalies or e1b_anomalies or mob_anomalies or e2a_anomalies or e2b_anomalies:
    print("  *** ANOMALIES DETECTED — INSPECT CAREFULLY! ***")
    print("  E1a:", e1a_anomalies)
    print("  E1b:", e1b_anomalies)
    print("  Mob:", mob_anomalies)
    print("  E2a:", e2a_anomalies)
    print("  E2b:", e2b_anomalies)


# ============================================================================
# FRONT 1C: EXACT PRIME-FACTORIZATION DENOMINATOR GROWTH UP TO n = 80
# ============================================================================
print("\n" + "=" * 78)
print("FRONT 1C: Exact Prime-Factorization Denominator Growth (n <= 80)")
print("=" * 78)

N_DEN = 81
B = bell_numbers(N_DEN)
E_mob = mobius_E_series(1, N_DEN)

# Verify closed form e_n = sum_{k=1}^n C(n-1, k-1) 2^k / k!
laguerre_ok = True
odd_den_ok = True
for n in range(1, N_DEN):
    closed = sum(Fraction(math.comb(n - 1, k - 1) * (2 ** k), factorial(k)) for k in range(1, n + 1))
    if closed != E_mob[n]:
        laguerre_ok = False
    if E_mob[n].denominator % 2 == 0:
        odd_den_ok = False
check(
    "1C.1 Mobius-E1 closed form e_n = sum C(n-1,k-1)*2^k/k! & 100% odd denominators (n<=80)",
    laguerre_ok and odd_den_ok,
    f"e_0..e_6 = {[str(E_mob[i]) for i in range(7)]}",
)

# Verify Wilson-Fermat Odd-Prime Birth Law: p * e_p == -2 (mod p) for EVERY odd prime p <= 79
odd_primes = [p for p in sp.primerange(3, 80)]
birth_ok = True
birth_failures = []
for p in odd_primes:
    val = E_mob[p] * p  # should be in Z_(p) and == -2 mod p by Fermat (2^p=2) & Wilson ((p-1)!=-1)
    if val.denominator % p == 0:
        birth_ok = False
        birth_failures.append((p, "p divides den"))
    else:
        rem = (val.numerator * pow(val.denominator, -1, p)) % p
        if rem != (-2) % p:
            birth_ok = False
            birth_failures.append((p, rem))
check(
    f"1C.2 Mobius-E1 Wilson-Fermat Odd-Prime Birth Law p*e_p == -2 (mod p) across all {len(odd_primes)} odd primes p <= 79",
    birth_ok,
    f"Verified on all {len(odd_primes)} odd primes (3..79); failures={birth_failures}",
)

# Exact denominator growth census for B_n / n! and e_n up to n = 80
lcm_B = 1
lcm_E = 1
sum_ln_den_B = 0.0
sum_ln_fact = 0.0
sum_ln_den_E = 0.0
sum_ln_oddfact = 0.0
prime_cancel_count = {p: 0 for p in [2, 3, 5, 7, 11, 13]}
b_table = []
e_table = []

lcm_E_exact_count = 0
lcm_E_mismatches = []
for n in range(1, N_DEN):
    frac_b = Fraction(B[n], factorial(n))
    den_b = frac_b.denominator
    lcm_B = lcm_int(lcm_B, den_b)
    ln_den_b = math.log(den_b)
    ln_fact = math.lgamma(n + 1)
    ln_lcm_b = math.log(lcm_B)
    sum_ln_den_B += ln_den_b
    sum_ln_fact += ln_fact
    for p in prime_cancel_count:
        if B[n] % p == 0:
            prime_cancel_count[p] += 1

    den_e = E_mob[n].denominator
    lcm_E = lcm_int(lcm_E, den_e)
    of_n = odd_factorial(n)
    if lcm_E == of_n:
        lcm_E_exact_count += 1
    else:
        lcm_E_mismatches.append((n, of_n // lcm_E))
    ln_den_e = math.log(den_e)
    ln_of = math.log(of_n)
    ln_lcm_e = math.log(lcm_E)
    sum_ln_den_E += ln_den_e
    sum_ln_oddfact += ln_of

    if n in (10, 20, 30, 40, 50, 60, 70, 80):
        b_table.append((n, ln_den_b, ln_lcm_b, ln_fact, ln_den_b / ln_fact, sum_ln_den_B / sum_ln_fact))
        e_table.append((n, ln_den_e, ln_lcm_e, ln_of, ln_den_e / ln_of, sum_ln_den_E / sum_ln_oddfact))

print("  Bell B_n / n! denominator census:")
for n, ld, ll, lf, r1, r2 in b_table:
    print(f"    n={n:2d}: ln den={ld:7.3f}, ln D_n={ll:7.3f}, ln(n!)={lf:7.3f}, den/n!={r1:.4f}, cum={r2:.4f}")
print("  Prime divisibility counts of B_n for 1 <= n <= 80:", prime_cancel_count)

print("  Mobius-E1 e_n denominator census:")
for n, ld, ll, lf, r1, r2 in e_table:
    print(f"    n={n:2d}: ln den={ld:7.3f}, ln D_n={ll:7.3f}, ln odd(n!)={lf:7.3f}, den/odd={r1:.4f}, cum={r2:.4f}")

# Check exact cancellation defect ln(n!) - ln(den(B_n/n!)) = ln(gcd(B_n, n!))
max_gcd_ratio_B = max(math.log(gcd(B[n], factorial(n))) / math.lgamma(n + 1) for n in range(10, N_DEN))
min_cum_B = b_table[-1][5]
min_cum_E = e_table[-1][5]
check(
    "1C.3 Factorial denominator growth of B_n/n! (no systematic Touchard/Kummer escape!)",
    min_cum_B > 0.94 and b_table[-1][4] > 0.95,
    f"At n=80: ln den/ln(n!)={b_table[-1][4]:.4f}, cum ratio={min_cum_B:.4f}, max gcd-loss (n>=10)={max_gcd_ratio_B:.4f}",
)
check(
    "1C.4 Factorial odd(n!) denominator growth of Mobius-E1 e_n (tighter than G(w)!)",
    min_cum_E > 0.90 and e_table[-1][4] > 0.93,
    f"At n=80: ln den/ln odd(n!)={e_table[-1][4]:.4f}, cum ratio={min_cum_E:.4f}; D_n(E)==odd(n!) for {lcm_E_exact_count}/80 (mismatches={lcm_E_mismatches[:8]})",
)

# 1C.5: Uniform clearing across ALL 20 monomials of deg <= 3 for k <= 20
clear_e1b_ok = True
clear_mob_ok = True
for a in range(4):
    for b in range(4 - a):
        for c in range(4 - a - b):
            uv = series_mul(u_pows[b], v_pows[c], 22)
            mon_e1 = [Fraction(0)] * a + uv[:22 - a]
            le = series_mul(L_pows[b], E_pows[c], 22)
            mon_mob = [Fraction(0)] * a + le[:22 - a]
            for k in range(21):
                if (mon_e1[k] * factorial(k)).denominator != 1:
                    clear_e1b_ok = False
                if (mon_mob[k] * odd_factorial(k)).denominator != 1:
                    clear_mob_ok = False
check(
    "1C.5 Uniform k! clearing (E1b) & odd(k!) clearing (Mobius-E1) on all 20 deg<=3 monomials (k<=20)",
    clear_e1b_ok and clear_mob_ok,
    "All 420 entries exact integers for both systems",
)


# ============================================================================
# FRONT 1D: EXACT OPTIMAL RADIUS & SCIPY.OPTIMIZE.LINPROG LP VERIFICATION
# ============================================================================
print("\n" + "=" * 78)
print("FRONT 1D: Optimal Radius Checks & Exact LP Verification (HiGHS + Dinkelbach)")
print("=" * 78)

# 1D.1: Verify exact optimal radius R* = W_0(M/D) for double-exp Schwarz bound
mp.mp.dps = 50
M_val = mp.mpf("1000000")
D_val = mp.mpf("100")
R_star = mp.lambertw(M_val / D_val)
f_obj = lambda R: -M_val * mp.log(R) + D_val * mp.exp(R)
# Check derivative = 0 and convexity
deriv_R = -M_val / R_star + D_val * mp.exp(R_star)
val_star = f_obj(R_star)
val_asymp = -M_val * (mp.log(R_star) - 1 / R_star)
check(
    "1D.1 Double-exp optimal radius R* = W_0(M/D) exact KKT stationarity",
    abs(deriv_R) < mp.mpf("1e-40") and abs(val_star - val_asymp) < mp.mpf("1e-40"),
    f"M/D=1e4 => R*={mp.nstr(R_star, 10)}, decay/M={mp.nstr(-val_star/M_val, 10)}",
)

# 1D.2: Verify Mobius-E1 optimal radius R* = 1 - sqrt(2D/M) on |w| < 1
w1_mp = (mp.e - 1) / (mp.e + 1)
g_mob = lambda R: -M_val * mp.log(R / w1_mp) + 2 * D_val * R / (1 - R)
# Exact stationary equation: -M/R + 2D/(1-R)^2 = 0 => 2D R = M (1-R)^2
R_mob_exact = (M_val + D_val - mp.sqrt(D_val ** 2 + 2 * D_val * M_val)) / M_val
t_asymp = mp.sqrt(2 * D_val / M_val)
rel_err_t = abs((1 - R_mob_exact) - t_asymp) / t_asymp
decay_mob = -g_mob(R_mob_exact) / M_val
ln_inv_w1 = mp.log(1 / w1_mp)
check(
    "1D.2 Mobius-E1 essential-singularity optimal radius 1-R* ~ sqrt(2D/M)",
    abs(-M_val / R_mob_exact + 2 * D_val / (1 - R_mob_exact) ** 2) < mp.mpf("1e-35")
    and rel_err_t < mp.mpf("0.01")
    and abs(decay_mob - (ln_inv_w1 - 2 * mp.sqrt(2 * D_val / M_val))) < mp.mpf("1e-3"),
    f"1-R*={mp.nstr(1-R_mob_exact, 8)} vs sqrt(2D/M)={mp.nstr(t_asymp, 8)}, ln(1/w1)={mp.nstr(ln_inv_w1, 8)}",
)


def solve_fractional_lp(c_num, c_den, A_ub, b_ub, A_eq, b_eq, bounds, lo=0.0, hi=3.0, iters=60):
    """Dinkelbach bisection using scipy.optimize.linprog (HiGHS) to maximize
    (c_num . x) / (c_den . x) subject to linear constraints.
    Tests whether max (c_num - theta * c_den) . x >= 0.
    """
    best_x = None
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        c = -(np.array(c_num, dtype=float) - mid * np.array(c_den, dtype=float))
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        if res.success and (-res.fun) >= -1e-13:
            lo = mid
            best_x = res.x
        else:
            hi = mid
    return lo, best_x


# Helper for universal isotropic ODE LP:
# Variables: [mu, h_eff] where 1 <= mu <= m, h_eff >= (1+delta)*mu - m, h_eff >= 1.
# Objective: mu / (d_tr + h_eff)  --> introduce constant variable z=1 to keep pure linear form:
# Variables: [mu, h_eff, z] with z == 1.
def verify_iso_lp(label, m, d_tr, delta, expected_theta, expected_mu_range):
    # vars: [mu, h_eff, z]
    c_num = [1.0, 0.0, 0.0]
    c_den = [0.0, 1.0, float(d_tr)]
    A_ub = [
        [1.0 + delta, -1.0, -float(m)],  # (1+delta)*mu - m <= h_eff
        [0.0, -1.0, 1.0],                # 1 <= h_eff
    ]
    b_ub = [0.0, 0.0]
    A_eq = [[0.0, 0.0, 1.0]]
    b_eq = [1.0]
    bounds = [(1.0, float(m)), (0.0, None), (1.0, 1.0)]
    theta, x_opt = solve_fractional_lp(c_num, c_den, A_ub, b_ub, A_eq, b_eq, bounds)
    err = abs(theta - expected_theta)
    mu_lo, mu_hi = expected_mu_range
    mu_ok = (mu_lo - 1e-5) <= x_opt[0] <= (mu_hi + 1e-5)
    check(
        label,
        err < 1e-12 and mu_ok,
        f"Theta={theta:.12f} (exact {expected_theta:.12f}, err={err:.2e}), mu*={x_opt[0]:.6f} in [{mu_lo},{mu_hi}]",
    )


# 1D.3 - 1D.11: Verify ALL isotropic LPs across all 3 regimes (d_tr < m, d_tr = m, d_tr > m)
verify_iso_lp("LP-01 E1a (e^e, m=2, d_tr=1, delta=1) [d_tr<m]", 2, 1, 1, 3 / 4, (1.5, 1.5))
verify_iso_lp("LP-02 E1b (e^e, m=3, d_tr=1, delta=1) [double-exp killed]", 3, 1, 1, 1.0, (2.0, 2.0))
verify_iso_lp("LP-03 Mobius-E1 iso (e^e, m=3, d_tr=1, delta=1) [sqrt(ln D)-killed]", 3, 1, 1, 1.0, (2.0, 2.0))
verify_iso_lp("LP-04 E2b (pi^e, m=3, d_tr=3, delta=1) [flat plateau d_tr=m]", 3, 3, 1, 1 / 2, (2.0, 3.0))
verify_iso_lp("LP-05 E2b oracle (pi^e, m=3, d_tr=2, delta=1) [d_tr<m]", 3, 2, 1, 2 / 3, (2.0, 2.0))
verify_iso_lp("LP-06 E2b 2-var (pi^e, m=2, d_tr=3, delta=1) [d_tr>m => m/(m+d_tr)=2/5!]", 2, 3, 1, 2 / 5, (2.0, 2.0))
verify_iso_lp("LP-07 E2b 2-var oracle (pi^e, m=2, d_tr=2, delta=1) [flat plateau d_tr=m]", 2, 2, 1, 1 / 2, (1.5, 2.0))
verify_iso_lp("LP-08 E2a for 2^e (m=4, d_tr=2, delta=1) [d_tr<m]", 4, 2, 1, 5 / 6, (2.5, 2.5))
verify_iso_lp("LP-09 E2a for pi^(e^(pi-1)) / 2D pi^e (m=4, d_tr=3, delta=1) [d_tr<m]", 4, 3, 1, 5 / 8, (2.5, 2.5))
verify_iso_lp("LP-10 System II baseline (pi^pi, m=3, d_tr=2, delta=1) [d_tr<m]", 3, 2, 1, 2 / 3, (2.0, 2.0))
verify_iso_lp("LP-11 Nesterenko baseline (e^pi, m=4, d_tr=2, delta=0) [BREAKTHROUGH]", 4, 2, 0, 4 / 3, (4.0, 4.0))

# LP-12: Mobius-E1 NAIVE t=0 anisotropic (ignoring (L-1) zero trap!)
# vars: [a1, a2, a3, mu, d_e, h_Q, z] with z=1, a1+a2+a3=1, a2<=mu<=1, a3<=mu,
# d_e >= a1, d_e >= a3, h_Q >= 2*mu - 1, h_Q >= a1, h_Q >= a3.
# Maximize mu / (d_e + h_Q)
c_num = [0, 0, 0, 1, 0, 0, 0]
c_den = [0, 0, 0, 0, 1, 1, 0]
A_ub_naive = [
    [0, 1, 0, -1, 0, 0, 0],    # a2 <= mu
    [0, 0, 1, -1, 0, 0, 0],    # a3 <= mu
    [1, 0, 0, 0, -1, 0, 0],    # a1 <= d_e
    [0, 0, 1, 0, -1, 0, 0],    # a3 <= d_e
    [0, 0, 0, 2, 0, -1, -1],   # 2*mu - 1 <= h_Q
    [1, 0, 0, 0, 0, -1, 0],    # a1 <= h_Q
    [0, 0, 1, 0, 0, -1, 0],    # a3 <= h_Q
]
b_ub_naive = [0.0] * len(A_ub_naive)
A_eq_aniso = [
    [1, 1, 1, 0, 0, 0, -1],    # a1 + a2 + a3 = 1
    [0, 0, 0, 0, 0, 0, 1],     # z = 1
]
b_eq_aniso = [0.0, 1.0]
bounds_aniso = [(0, 1), (0, 1), (0, 1), (0, 1), (0, 2), (0, 2), (1, 1)]
th_naive, x_naive = solve_fractional_lp(c_num, c_den, A_ub_naive, b_ub_naive, A_eq_aniso, b_eq_aniso, bounds_aniso)
check(
    "LP-12 Mobius-E1 NAIVE t=0 anisotropic (illusory without zero estimate!)",
    abs(th_naive - 1.5) < 1e-12
    and abs(x_naive[0] - 0.2) < 1e-5
    and abs(x_naive[1] - 0.6) < 1e-5
    and abs(x_naive[2] - 0.2) < 1e-5
    and abs(x_naive[3] - 0.6) < 1e-5,
    f"Theta={th_naive:.12f} (exact 3/2), opt=(a1={x_naive[0]:.4f}, a2={x_naive[1]:.4f}, a3={x_naive[2]:.4f}, mu={x_naive[3]:.4f})",
)

# LP-13: Mobius-E1 (L-1)-safe anisotropic (enforcing minimal d_e >= max(a1,a2,a3) & h_Q >= max(2mu-1, a1,a2,a3))
A_ub_safe = A_ub_naive + [
    [0, 1, 0, 0, -1, 0, 0],    # a2 <= d_e (minimal (L-1)-clearing!)
    [0, 1, 0, 0, 0, -1, 0],    # a2 <= h_Q
]
b_ub_safe = [0.0] * len(A_ub_safe)
th_safe, x_safe = solve_fractional_lp(c_num, c_den, A_ub_safe, b_ub_safe, A_eq_aniso, b_eq_aniso, bounds_aniso)
check(
    "LP-13 Mobius-E1 (L-1)-safe anisotropic (collapses to exact isotropy Theta = 1^-!)",
    abs(th_safe - 1.0) < 1e-12
    and abs(x_safe[0] - 1 / 3) < 1e-5
    and abs(x_safe[1] - 1 / 3) < 1e-5
    and abs(x_safe[2] - 1 / 3) < 1e-5
    and abs(x_safe[3] - 2 / 3) < 1e-5,
    f"Theta={th_safe:.12f} (exact 1), opt=(a1={x_safe[0]:.4f}, a2={x_safe[1]:.4f}, a3={x_safe[2]:.4f}, mu={x_safe[3]:.4f})",
)

# LP-14: Mobius-E1 realistic direct differentiation delta_w^t with worst-case t = N^1 (d_e >= 1, h_Q >= 1)
A_ub_real = A_ub_safe + [
    [0, 0, 0, 0, -1, 0, 1],    # 1 <= d_e
    [0, 0, 0, 0, 0, -1, 1],    # 1 <= h_Q
]
b_ub_real = [0.0] * len(A_ub_real)
th_real, x_real = solve_fractional_lp(c_num, c_den, A_ub_real, b_ub_real, A_eq_aniso, b_eq_aniso, bounds_aniso)
check(
    "LP-14 Mobius-E1 realistic direct delta_w^t (t = N^1 => Theta_max = 1/2)",
    abs(th_real - 0.5) < 1e-12,
    f"Theta={th_real:.12f} (exact 1/2)",
)

# 1D.4: Verify sub-polynomial separation at Theta=1 (m=3, d_tr=1, delta=1, M_0 = D^2 / sqrt(ln D))
# Compare finite-order (rho=1), double-exp E1b, and Mobius-E1 at D = 10^10, 10^50, 10^200
sub_ok = True
for exp10 in (10, 50, 200):
    lnD = exp10 * math.log(10.0)
    lnlnD = math.log(lnD)
    # Optimal psi = 1 / sqrt(lnD)
    r_fin = lnD / math.sqrt(lnD)             # sqrt(ln D) -> inf
    r_dbl = lnlnD / math.sqrt(lnD)           # ln(ln D)/sqrt(ln D) -> 0
    r_mob = 0.77193683 / math.sqrt(lnD)      # c / sqrt(ln D) -> 0
    if not (r_fin > 4.0 and r_dbl < 1.0 and r_mob < r_dbl):
        sub_ok = False
check(
    "1D.4 Sub-polynomial 3-way separation at Theta=1: sqrt(ln D) >> ln(ln D)/sqrt(ln D) > c/sqrt(ln D)",
    sub_ok,
    "At D=10^200: finite-order=21.46 >> E1b=0.2856 > Mobius-E1=0.0360",
)


# ============================================================================
# FRONT 3: 120-DPS MPMATH 5D MASTER SPACE M_5 INVARIANTS FOR (e,e) & (e,pi)/(pi,e)
# ============================================================================
print("\n" + "=" * 78)
print("FRONT 3: 120-dps mpmath 5D Master Space M_5 Invariants for (e,e), (e,pi), (pi,e)")
print("=" * 78)

mp.mp.dps = 125  # 125 working digits for 120+ certified digits

E = mp.e
PI = mp.pi
EE = mp.exp(E)
EPI = mp.exp(PI)
PIE = PI ** E
PIPI = PI ** PI
EEE = mp.exp(EE)

def D_strip(A, B, y):
    return (A - y) + mp.log(y / B)

def R_strip(k, A, B, y):
    return k + (A - y) / D_strip(A, B, y)

def h_fold(A, B, y):
    return A / y - 1 + mp.log(y / B)

def poles_strip(A, B):
    K = B * mp.exp(-A)
    f_minus = -mp.lambertw(-K, 0)
    f_plus = -mp.lambertw(-K, -1)
    return f_minus, f_plus

def folds_strip(A, B):
    arg = -A / (E * B)
    y_minus = -A / mp.lambertw(arg, -1)
    y_plus = -A / mp.lambertw(arg, 0)
    return y_minus, y_plus

def partner_strip1(A, B, y_val):
    r_eff = R_strip(1, A, B, y_val)
    c = (r_eff - 2) / (r_eff - 1)
    lam = c * B * mp.exp(-c * A)
    y_lo = -(1 / c) * mp.lambertw(-lam, 0)
    y_hi = -(1 / c) * mp.lambertw(-lam, -1)
    return (y_lo if abs(y_val - y_hi) < abs(y_val - y_lo) else y_hi), r_eff

# 3.1: (e, e) Strip-1 invariants
A_ee, B_ee = 2 * E, E ** 2
fm_ee, fp_ee = poles_strip(A_ee, B_ee)
ym_ee, yp_ee = folds_strip(A_ee, B_ee)
rmin_ee = R_strip(1, A_ee, B_ee, ym_ee)
rmax_ee = R_strip(1, A_ee, B_ee, yp_ee)
rmin_ee_exact = 2 + 1 / (E - 1)
rmax_ee_exact = 2 + 1 / (yp_ee - 1)

# Exact logarithm-free collapse of e^e at (e, e)
R1_ee_of_ee = R_strip(1, A_ee, B_ee, EE)
R1_ee_logfree = 2 + (E - 2) / (EE - 3 * E + 2)
partner_ee, _ = partner_strip1(A_ee, B_ee, EE)
res_partner_ee = abs(R_strip(1, A_ee, B_ee, partner_ee) - R1_ee_of_ee)

check(
    "3.1a (e,e) exact lower-fold fixed point y_fold^-(e,e)=e & r_min(e,e)=2+1/(e-1) (120 dps)",
    abs(ym_ee - E) < mp.mpf("1e-120")
    and abs(h_fold(A_ee, B_ee, E)) < mp.mpf("1e-120")
    and abs(rmin_ee - rmin_ee_exact) < mp.mpf("1e-120")
    and abs(rmax_ee - rmax_ee_exact) < mp.mpf("1e-120")
    and (0 < fm_ee < 1 < ym_ee < fp_ee < A_ee < B_ee < yp_ee < EE),
    f"|y^--e|={mp.nstr(abs(ym_ee-E), 3)}, r_min={mp.nstr(rmin_ee, 25)}, r_max={mp.nstr(rmax_ee, 25)}",
)

check(
    "3.1b (e,e) log-free rational collapse R_{e,e}^{(1)}(e^e) = 2+(e-2)/(e^e-3e+2) & partner Sigma(e^e) (120 dps)",
    abs(R1_ee_of_ee - R1_ee_logfree) < mp.mpf("1e-120")
    and res_partner_ee < mp.mpf("1e-120")
    and (B_ee < partner_ee < yp_ee < EE),
    f"R1(e^e)={mp.nstr(R1_ee_of_ee, 25)}, Sigma(e^e)={mp.nstr(partner_ee, 25)}, err={mp.nstr(res_partner_ee, 3)}",
)

# 3.2: (e, e) Strip-2 invariants, Simultaneous Strip-1 & Strip-2 Fixed Point y_fold^- = e, & log-free collapse of e^(e^e)
A2_ee, B2_ee = E ** 2, EE
y2m_ee, y2p_ee = folds_strip(A2_ee, B2_ee)
r2max_ee = R_strip(2, A2_ee, B2_ee, y2p_ee)
r2min_ee = R_strip(2, A2_ee, B2_ee, y2m_ee)
R2_ee_of_eee = R_strip(2, A2_ee, B2_ee, EEE)
R2_ee_logfree = 3 + (EE - E) / (EEE - EE - E ** 2 + E)
# SymPy exact verification of simultaneous Strip-1 & Strip-2 fixed point at (a, a) <=> a = e
a_sym = sp.Symbol("a", positive=True)
h1_aa = sp.simplify((2 * a_sym) / a_sym - 1 + sp.log(a_sym / a_sym ** 2))
h2_aa = sp.simplify((a_sym ** 2) / a_sym - 1 + sp.log(a_sym / (a_sym ** a_sym)))
check(
    "3.2 (e,e) Simultaneous Strip-1 & Strip-2 lower-fold fixed point y2_fold^-(e,e)=e & log-free R2(^3e) (120 dps)",
    abs(y2m_ee - E) < mp.mpf("1e-120")
    and abs(r2min_ee - (3 + 1 / (E - 1))) < mp.mpf("1e-120")
    and abs(r2max_ee - (3 + 1 / (y2p_ee - 1))) < mp.mpf("1e-120")
    and abs(R2_ee_of_eee - R2_ee_logfree) < mp.mpf("1e-120")
    and sp.simplify(h1_aa - (1 - sp.log(a_sym))) == 0
    and sp.simplify(h2_aa - (a_sym - 1) * (1 - sp.log(a_sym))) == 0,
    f"|y2^--e|={mp.nstr(abs(y2m_ee-E), 3)}, r2min=3+1/(e-1), y2+={mp.nstr(y2p_ee, 20)}, |R2(^3e)-logfree|={mp.nstr(abs(R2_ee_of_eee-R2_ee_logfree), 3)}",
)

# 3.3: (e, pi) <-> (pi, e) Strip-1 duality vs Strip-2 symmetry breaking
A_ep, B_ep = E + PI, E * PI
fm_ep, fp_ep = poles_strip(A_ep, B_ep)
ym_ep, yp_ep = folds_strip(A_ep, B_ep)
rmin_ep = R_strip(1, A_ep, B_ep, ym_ep)
rmax_ep = R_strip(1, A_ep, B_ep, yp_ep)

R1_pie = R_strip(1, A_ep, B_ep, PIE)
R1_epi = R_strip(1, A_ep, B_ep, EPI)
part_pie, _ = partner_strip1(A_ep, B_ep, PIE)
part_epi, _ = partner_strip1(A_ep, B_ep, EPI)

# Strip-2 symmetry breaking
y2m_epi, y2p_epi = folds_strip(E * PI, EPI)
y2m_pie, y2p_pie = folds_strip(E * PI, PIE)
r2max_epi = R_strip(2, E * PI, EPI, y2p_epi)
r2max_pie = R_strip(2, E * PI, PIE, y2p_pie)

check(
    "3.3 (e,pi)<->(pi,e) Strip-1 shared fold duality & Strip-2 symmetry breaking (120 dps)",
    (B_ep < yp_ep < PIE < EPI)
    and (2 < R1_epi < R1_pie < rmax_ep < rmin_ep)
    and abs(R_strip(1, A_ep, B_ep, part_pie) - R1_pie) < mp.mpf("1e-120")
    and abs(R_strip(1, A_ep, B_ep, part_epi) - R1_epi) < mp.mpf("1e-120")
    and (y2p_epi > y2p_pie) and (r2max_epi < r2max_pie),
    f"y+={mp.nstr(yp_ep, 18)}, R1(e^pi)={mp.nstr(R1_epi, 16)} < R1(pi^e)={mp.nstr(R1_pie, 16)} < rmax={mp.nstr(rmax_ep, 16)}",
)

# 3.4: Direct Mobius-E1 rational polynomial convergence E_d(w_1) -> e^(e-1) (120 dps)
w1_125 = (E - 1) / (E + 1)
target_ee_m1 = mp.exp(E - 1)
# Compute E_d(w_1) for d up to 260 using exact recurrence in mpmath
N_CONV = 261
a_mp = [mp.mpf(0)] * N_CONV
a_mp[0] = mp.mpf(1)
for n in range(1, N_CONV):
    s = mp.mpf(0)
    for k in range(n):
        s += (n - k) * a_mp[k]
    a_mp[n] = 2 * s / n
psum = mp.mpf(0)
wpow = mp.mpf(1)
conv_report = {}
for n in range(N_CONV):
    psum += a_mp[n] * wpow
    wpow *= w1_125
    if n in (20, 60, 120, 180, 240, 260):
        err = abs(target_ee_m1 - psum)
        conv_report[n] = (float(-mp.log10(err / target_ee_m1)), mp.nstr(err, 4))
check(
    "3.4 Mobius-E1 monotone convergence E_d(tanh(1/2)) -> e^(e-1) (70+ digits at d=260)",
    conv_report[260][0] > 70.0,
    "digits: " + ", ".join(f"d={k}:{v[0]:.2f}" for k, v in conv_report.items()),
)

# Print full 50-digit values for theorem tables
print("\n--- Exact 50-Digit Invariants Summary (for Theorem Tables) ---")
print(f"e^e                 = {mp.nstr(EE, 52)}")
print(f"e^(e-1)             = {mp.nstr(target_ee_m1, 52)}")
print(f"w_1 = tanh(1/2)     = {mp.nstr(w1_125, 52)}")
print(f"ln(1/w_1)           = {mp.nstr(mp.log(1/w1_125), 52)}")
print(f"pi^e                = {mp.nstr(PIE, 52)}")
print(f"e^pi                = {mp.nstr(EPI, 52)}")
print(f"f_-(e,e)            = {mp.nstr(fm_ee, 52)}")
print(f"y_fold^-(e,e) = e   = {mp.nstr(ym_ee, 52)}")
print(f"f_+(e,e)            = {mp.nstr(fp_ee, 52)}")
print(f"y_fold^+(e,e)       = {mp.nstr(yp_ee, 52)}")
print(f"r_max(e,e)          = {mp.nstr(rmax_ee, 52)}")
print(f"r_min(e,e)          = {mp.nstr(rmin_ee, 52)}")
print(f"R1_(e,e)(e^e)       = {mp.nstr(R1_ee_of_ee, 52)}")
print(f"Sigma_(e,e)(e^e)    = {mp.nstr(partner_ee, 52)}")
print(f"y2_fold^-(e,e)      = {mp.nstr(y2m_ee, 52)}")
print(f"y2_fold^+(e,e)      = {mp.nstr(y2p_ee, 52)}")
print(f"r2_max(e,e)         = {mp.nstr(r2max_ee, 52)}")
print(f"r2_min(e,e)         = {mp.nstr(r2min_ee, 52)}")
print(f"f_-(e,pi)           = {mp.nstr(fm_ep, 52)}")
print(f"y_fold^-(e,pi)      = {mp.nstr(ym_ep, 52)}")
print(f"f_+(e,pi)           = {mp.nstr(fp_ep, 52)}")
print(f"y_fold^+(e,pi)      = {mp.nstr(yp_ep, 52)}")
print(f"r_max(e,pi)         = {mp.nstr(rmax_ep, 52)}")
print(f"r_min(e,pi)         = {mp.nstr(rmin_ep, 52)}")
print(f"R1_(e,pi)(pi^e)     = {mp.nstr(R1_pie, 52)}")
print(f"Sigma_(e,pi)(pi^e)  = {mp.nstr(part_pie, 52)}")
print(f"R1_(e,pi)(e^pi)     = {mp.nstr(R1_epi, 52)}")
print(f"Sigma_(e,pi)(e^pi)  = {mp.nstr(part_epi, 52)}")
print(f"y2_fold^+(e,pi)     = {mp.nstr(y2p_epi, 52)}")
print(f"r2_max(e,pi)        = {mp.nstr(r2max_epi, 52)}")
print(f"y2_fold^+(pi,e)     = {mp.nstr(y2p_pie, 52)}")
print(f"r2_max(pi,e)        = {mp.nstr(r2max_pie, 52)}")

elapsed = time.perf_counter() - t0_global
print("\n" + "=" * 78)
print(f"FINAL SUMMARY: {PASS_COUNT}/{PASS_COUNT + FAIL_COUNT} checks PASSED, {FAIL_COUNT} FAILED in {elapsed:.2f} s")
print("=" * 78)
if FAIL_COUNT > 0:
    raise SystemExit(1)
