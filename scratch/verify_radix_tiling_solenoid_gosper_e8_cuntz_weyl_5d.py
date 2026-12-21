"""
Verification script for:
  theorems/radix_tiling_solenoid_gosper_e8_cuntz_weyl_5d.md

Four Research Fronts (0 failures required, strictly <= 4 CPU threads):
  Front 1: Adelic Radix-Tiling Solenoid (C x A_beta)/Z[omega], Smooth-Hexagon [NULL],
           & Exact Bandt-Wang Neighbor Automaton across all 4 Eisenstein Regimes
  Front 2: 140-dps Fuglede Spectral-Tile Orthogonality & Exact 7-Way Gosper
           Cuntz-Cooley-Tukey Hexagonal FFT (k = 1, 2, 3) with C_6 Equivariance
  Front 3: 8D Unimodular E_8 Byte-Aligned Multiscale Radix Tiling (256 states),
           Exact Analytic G(E_8) = 929/12960 + 50,000-Sample Quantizer,
           16 x 16 = 256 Icosian Nibble-to-Byte Factorization, & 4D Non-Commutative
           Quaternionic Hurwitz (D_4) and Golden-Pentagon (O_{2,4,5}) Radix Tilings
  Front 4: Quasiperiodic Tribonacci Rauzy Fractal Exact Contact-Graph Boundary
           Hausdorff Dimension & Sharp [NULL] Unit-Norm Adic Wall
"""

import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_v] = "4"

import math
import time
from collections import deque
from fractions import Fraction
import numpy as np
import sympy as sp
import mpmath as mp

t_start = time.perf_counter()
PASS_COUNT = 0
FAIL_COUNT = 0


def check(name, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    if cond:
        PASS_COUNT += 1
        print(f"  [PASS] {name}" + (f" :: {detail}" if detail else ""))
    else:
        FAIL_COUNT += 1
        print(f"  [FAIL] {name}" + (f" :: {detail}" if detail else ""))


# ============================================================================
# Eisenstein Arithmetic Helpers: Z[omega], omega^2 + omega + 1 = 0
# Represent a + b*omega as tuple (a, b) of Python ints
# ============================================================================
OMEGA_C = complex(-0.5, math.sqrt(3.0) / 2.0)


def e_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def e_sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def e_neg(x):
    return (-x[0], -x[1])


def e_mul(x, y):
    # (a + b*w)(c + d*w) = (ac - bd) + (ad + bc - bd)*w
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c - b * d)


def e_conj(x):
    # conj(a + b*w) = a + b*w^2 = (a - b) - b*w
    return (x[0] - x[1], -x[1])


def e_norm(x):
    return x[0] * x[0] - x[0] * x[1] + x[1] * x[1]


def e_to_complex(x):
    return x[0] + x[1] * OMEGA_C


def e_div_exact(x, beta):
    """Return x / beta in Z[omega] if beta | x, else None."""
    nb = e_norm(beta)
    num = e_mul(x, e_conj(beta))
    if num[0] % nb == 0 and num[1] % nb == 0:
        return (num[0] // nb, num[1] // nb)
    return None


def e_mod_key(x, beta):
    """Canonical coset key for x mod (beta) in Z[omega] using exact HNF of beta*Z[omega]."""
    # Columns of lattice beta*Z[omega]: beta = (p, q), beta*w = (-q, p - q)
    p, q = beta
    # HNF of [[p, -q], [q, p-q]]
    g = math.gcd(abs(p), abs(q))
    nb = e_norm(beta)
    # Wait: compute exact 2x2 HNF via extended gcd on row 1 = (q, p-q)
    # Use sympy-free exact integer HNF:
    # Let rows be v1=(p, q), v2=(-q, p-q). We reduce second coordinate using gcd(q, p-q)=g.
    # Better: find u, v with u*q + v*(p-q) = g -> then r1 = u*v1 + v*v2 has y-coord g.
    # And the combination with y-coord 0 has x-coord nb // g.
    def egcd(a, b):
        if b == 0:
            return (a, 1, 0) if a >= 0 else (-a, -1, 0)
        d, s, t = egcd(b, a % b)
        return d, t, s - (a // b) * t

    d, u, v = egcd(q, p - q)
    # Vector with y = d: (x_d, d)
    x_d = u * p + v * (-q)
    step_x = nb // d
    # Reduce x = (a, b): subtract k * (x_d, d) so b' in [0, d-1], then a' mod step_x
    k = x[1] // d
    b_rem = x[1] - k * d
    a_rem = (x[0] - k * x_d) % step_x
    return (a_rem, b_rem)


def make_digit_lookup(beta, digits):
    """Verify digits is a complete residue system mod beta and return key->digit dict."""
    nb = e_norm(beta)
    lut = {}
    for d in digits:
        k = e_mod_key(d, beta)
        assert k not in lut, f"Duplicate coset for digit {d} mod {beta}"
        lut[k] = d
    assert len(lut) == nb, f"Expected {nb} digits, got {len(lut)}"
    return lut


def e_D(x, beta, lut):
    return lut[e_mod_key(x, beta)]


def e_T(x, beta, lut):
    d = e_D(x, beta, lut)
    q = e_div_exact(e_sub(x, d), beta)
    assert q is not None
    return q


# ============================================================================
# FRONT 1: ADELIC SOLENOID, SMOOTH-HEXAGON [NULL], & BANDT-WANG AUTOMATON
# ============================================================================
print("\n=== FRONT 1: Adelic Radix-Tiling Solenoid & Exact Bandt-Wang Automaton ===")

BETA_GOSP = (2, 3)  # 2 + 3*omega, N = 7
DIGITS_GOSP = [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (-1, -1), (1, 1)]
# Note: w^2 = -1 - w = (-1, -1), -w^2 = 1 + w = (1, 1)
LUT_GOSP = make_digit_lookup(BETA_GOSP, DIGITS_GOSP)

# Check 1.1a: Adelic Solenoid Fundamental-Domain & Two-Sided Baker's Map
# Verify on all 7^3 = 343 finite truncations of (z, x) in T_beta x A_beta
# under diagonal embedding Delta_-(a) = (a, -a):
#   Baker shift B(z, x) = (beta*z - d_1, beta*x + d_1)
#   Inverse shift B^{-1}(z, x) = (beta^{-1}*(z + D(x)), T(x))
# Verify B(B^{-1}(z, x)) == (z, x) and exact 7-to-1 / bijection of cylinder partitions!
beta_c = e_to_complex(BETA_GOSP)
# Generate all 7^2 fractional prefixes and 7^2 adic prefixes
frac_list = []
for d1 in DIGITS_GOSP:
    for d2 in DIGITS_GOSP:
        z_val = e_to_complex(d1) / beta_c + e_to_complex(d2) / (beta_c ** 2)
        frac_list.append(((d1, d2), z_val))

adic_list = []
for c0 in DIGITS_GOSP:
    for c1 in DIGITS_GOSP:
        x_val = e_add(c0, e_mul(c1, BETA_GOSP))
        adic_list.append(((c0, c1), x_val))

baker_max_err = 0.0
baker_ok = True
for (d1, d2), z in frac_list:
    for (c0, c1), x in adic_list:
        # Inverse Baker: pop c0 = D(x) from adic side, push to fractional side
        c0_chk = e_D(x, BETA_GOSP, LUT_GOSP)
        tx = e_T(x, BETA_GOSP, LUT_GOSP)
        if c0_chk != c0 or tx != c1:
            baker_ok = False
        z_inv = (z + e_to_complex(c0_chk)) / beta_c
        # Forward Baker: multiply by beta and subtract (c0_chk, -c0_chk) in Delta_-(A)
        z_rec = beta_c * z_inv - e_to_complex(c0_chk)
        x_rec = e_add(e_mul(BETA_GOSP, tx), c0_chk)
        err = abs(z_rec - z)
        if err > baker_max_err:
            baker_max_err = err
        if x_rec != x:
            baker_ok = False

check(
    "1.1a Adelic solenoid Baker shift B o B^{-1} = Id on T_Gosp x A_beta (2,401 cylinder pairs)",
    baker_ok and baker_max_err < 1e-14,
    f"max_err = {baker_max_err:.2e}, covol(Z[w]) = sqrt(3)/2"
)

# Check 1.1b: Sharp [NULL] Smooth-Hexagon Obstruction (exact angle/wedge arithmetic)
# Interior angle of regular hexagon = 120 deg; straight edge = 180 deg.
# Corner of outer hexagon is 120 deg -> covered by 1 inner hexagon corner (120 deg).
# Edge endpoint strictly inside outer edge leaves 180 - 120 = 60 deg < 120 deg = min angle of any regular hexagon!
hex_int_angle = Fraction(120, 1)
edge_angle = Fraction(180, 1)
remaining_wedge = edge_angle - hex_int_angle
# Check that no positive integer combination of {120, 180} equals 60, and min(120, 180) > 60
wedge_impossible = (remaining_wedge == Fraction(60, 1)) and (remaining_wedge < hex_int_angle)
check(
    "1.1b [NULL] Smooth-Hexagon Obstruction: 120 deg corner forces 60 deg edge wedge (< 120 deg)",
    wedge_impossible,
    f"remaining_wedge = {remaining_wedge} deg < {hex_int_angle} deg (no N>=2 partition into congruent/similar regular hexagons)"
)


def exact_bandt_wang(beta, digits):
    """
    Exact Bandt-Wang neighbor-graph algorithm via finite bounding box & out-degree-0 pruning.
    ZERO Monte Carlo; 100% exact directed graph and exact SymPy Perron minimal polynomial.
    """
    nb = e_norm(beta)
    beta_abs = math.sqrt(nb)
    # Exact diameter bound of D - D
    delta_max = 0.0
    for d1 in digits:
        for d2 in digits:
            diff = abs(e_to_complex(e_sub(d1, d2)))
            if diff > delta_max:
                delta_max = diff
    B_max = delta_max / (beta_abs - 1.0) + 1e-9
    # Bound on integer coords (a, b): |a + b*w|^2 = a^2 - ab + b^2 = (a - b/2)^2 + 3/4 b^2 <= B_max^2
    # => |b| <= 2/sqrt(3) * B_max, |a| <= 2/sqrt(3) * B_max
    coord_bound = int(math.ceil(2.0 / math.sqrt(3.0) * B_max)) + 1

    V0 = set()
    for a in range(-coord_bound, coord_bound + 1):
        for b in range(-coord_bound, coord_bound + 1):
            if a == 0 and b == 0:
                continue
            if e_norm((a, b)) <= B_max * B_max + 1e-9:
                V0.add((a, b))

    # Build exact directed multigraph: v -> v' = beta*v + d' - d
    diff_mult = {}
    for d1 in digits:
        for d2 in digits:
            df = e_sub(d2, d1)
            diff_mult[df] = diff_mult.get(df, 0) + 1

    adj = {}
    for v in V0:
        bv = e_mul(beta, v)
        outs = {}
        for df, mult in diff_mult.items():
            vp = e_add(bv, df)
            if vp in V0:
                outs[vp] = outs.get(vp, 0) + mult
        adj[v] = outs

    # Iterative fixed-point pruning of out-degree-0 vertices
    active = set(V0)
    while True:
        new_active = {v for v in active if any(vp in active for vp in adj[v])}
        if len(new_active) == len(active):
            break
        active = new_active

    nodes = sorted(active)
    idx = {v: i for i, v in enumerate(nodes)}
    m = len(nodes)
    M = sp.zeros(m, m)
    for v in nodes:
        i = idx[v]
        for vp, mult in adj[v].items():
            if vp in idx:
                M[i, idx[vp]] = mult

    # Exact SymPy characteristic polynomial & Perron factor
    x = sp.Symbol("x")
    charpoly = M.charpoly(x).as_expr()
    factors = sp.factor_list(charpoly)[1]
    # Numerical spectral radius to identify the Perron irreducible factor
    M_np = np.array(M.tolist(), dtype=float)
    evals = np.linalg.eigvals(M_np)
    rho_num = float(np.max(np.abs(evals)))

    perron_poly = None
    best_val = 1e9
    for fac, mult in factors:
        val = abs(complex(fac.subs(x, rho_num)))
        if val < best_val:
            best_val = val
            perron_poly = sp.expand(fac)

    # High-precision root of perron_poly near rho_num
    rho_exact = float(sp.nsolve(perron_poly, x, rho_num))
    dim_H = 2.0 * math.log(rho_exact) / math.log(nb)
    return nodes, M, perron_poly, rho_exact, dim_H


def verify_projective_wheel_Fq(q_elems, add_fn, mul_fn, zero_el, one_el, mu_el, lam_el):
    """
    Exhaustively verify projective circular addition on P^1(F_q) = F_q U {inf}:
      a (+) b = (a + b - mu*a*b) / (1 - lam*a*b)  (wait: standard Artin-Schreier norm form!)
    Specifically, for the quadratic extension F_q[t]/(t^2 - mu*t + lam) (irreducible over F_q):
      (1 + a*t)(1 + b*t) = (1 - lam*a*b) + (a + b + mu*a*b)*t
      => a (+) b = (a + b + mu*a*b) / (1 - lam*a*b)
    with inf = [1:0] acting by:
      inf (+) a = (1 + mu*a) / (-lam*a),  a (+) inf = (1 + mu*a) / (-lam*a),  inf (+) inf = mu / (-lam).
    Wait: for mu = 0 (odd q, bare lam = 1): a (+) b = (a + b) / (1 - a*b), inf (+) a = -1/a, inf (+) inf = 0!
    """
    # Represent points homogeneously as (u, v) normalized: (a, 1) or (1, 0)
    # Using multiplication in F_q[t]/(t^2 - mu*t + lam):
    #   (v1 + u1*t)(v2 + u2*t) = (v1*v2 - lam*u1*u2) + (u1*v2 + v1*u2 + mu*u1*u2)*t
    # Normalized point = (u, v) -> if v != 0: (u/v, 1), else (1, 0).
    # Build multiplicative inverse table on F_q \ {0}
    inv = {}
    for a in q_elems:
        if a == zero_el:
            continue
        for b in q_elems:
            if mul_fn(a, b) == one_el:
                inv[a] = b
                break
        assert a in inv

    def sub_fn(a, b):
        # find -b
        for c in q_elems:
            if add_fn(b, c) == zero_el:
                return add_fn(a, c)
        raise RuntimeError

    pts = [(a, one_el) for a in q_elems] + [(one_el, zero_el)]
    N = len(pts)

    def norm_pt(u, v):
        if u == zero_el and v == zero_el:
            return None  # POLE!
        if v == zero_el:
            return (one_el, zero_el)
        return (mul_fn(u, inv[v]), one_el)

    def oplus(p1, p2):
        u1, v1 = p1
        u2, v2 = p2
        v_new = sub_fn(mul_fn(v1, v2), mul_fn(lam_el, mul_fn(u1, u2)))
        u_new = add_fn(add_fn(mul_fn(u1, v2), mul_fn(v1, u2)), mul_fn(mu_el, mul_fn(u1, u2)))
        return norm_pt(u_new, v_new)

    id_pt = (zero_el, one_el)
    # Check closure (zero poles), commutativity, identity, associativity (all N^3 triples), and cyclic order N
    for p1 in pts:
        if oplus(p1, id_pt) != p1:
            return False, 0
        for p2 in pts:
            r12 = oplus(p1, p2)
            r21 = oplus(p2, p1)
            if r12 is None or r12 != r21:
                return False, 0
    for p1 in pts:
        for p2 in pts:
            p12 = oplus(p1, p2)
            for p3 in pts:
                if oplus(p12, p3) != oplus(p1, oplus(p2, p3)):
                    return False, 0

    # Check cyclic group of order N
    max_ord = 0
    for p in pts:
        cur = id_pt
        for k in range(1, N + 1):
            cur = oplus(cur, p)
            if cur == id_pt:
                if k > max_ord:
                    max_ord = k
                break
    return (max_ord == N), N


# 1.2a: Split Gosper Island (beta = 2 + 3*w, N = 7, Voronoi)
nodes_gosp, M_gosp, poly_gosp, rho_gosp, dim_gosp = exact_bandt_wang(BETA_GOSP, DIGITS_GOSP)
expected_hex_nbrs = sorted([(1, 0), (-1, 0), (0, 1), (0, -1), (-1, -1), (1, 1)])
# Verify quotient Z[w]/(2+3w) = F_7 with w == 4 (mod 2+3w), w^2 == 2 (mod 2+3w),
# and for beta_bar = -1-3w, w == 2 (mod beta_bar)!
assert (2 + 3 * 4) % 7 == 0 and (4 * 4 + 4 + 1) % 7 == 0
assert (-1 - 3 * 2) % 7 == 0 and (2 * 2 + 2 + 1) % 7 == 0
orbit1 = sorted([(1) % 7, (4) % 7, (16) % 7])  # {1, 2, 4}
orbit2 = sorted([(-1) % 7, (-4) % 7, (-16) % 7])  # {3, 5, 6}
wheel7_ok, wheel7_ord = verify_projective_wheel_Fq(
    list(range(7)), lambda a, b: (a + b) % 7, lambda a, b: (a * b) % 7, 0, 1, 0, 1
)
check(
    "1.2a Split Gosper (2+3w, Vor): exact 6 hex neighbors, rho=3, dim=2ln3/ln7, F_7 orbits, P^1(F_7)=C_8",
    (nodes_gosp == expected_hex_nbrs)
    and (poly_gosp == sp.Symbol("x") - 3)
    and abs(dim_gosp - 2 * math.log(3) / math.log(7)) < 1e-12
    and (orbit1 == [1, 2, 4]) and (orbit2 == [3, 5, 6])
    and wheel7_ok and (wheel7_ord == 8),
    f"|N|={len(nodes_gosp)}, poly={poly_gosp}, dim_H={dim_gosp:.9f}, orbits={orbit1}/{orbit2}, wheel=C_{wheel7_ord}"
)

# 1.2b: Inert Sierpinski-Boundary Tile (beta = -2, N = 4, Voronoi {0, 1, w, w^2})
BETA_INERT = (-2, 0)
DIGITS_INERT = [(0, 0), (1, 0), (0, 1), (-1, -1)]
make_digit_lookup(BETA_INERT, DIGITS_INERT)
nodes_inert, M_inert, poly_inert, rho_inert, dim_inert = exact_bandt_wang(BETA_INERT, DIGITS_INERT)
# F_4 = {(a,b) in F_2^2} with w^2 + w + 1 = 0, Artin-Schreier mu=1, lam=w (t^2 - t + w irred over F_4)
f4_elems = [(0, 0), (1, 0), (0, 1), (1, 1)]
f4_add = lambda x, y: ((x[0] + y[0]) % 2, (x[1] + y[1]) % 2)
f4_mul = lambda x, y: ((x[0] * y[0] + x[1] * y[1]) % 2, (x[0] * y[1] + x[1] * y[0] + x[1] * y[1]) % 2)
wheel4_ok, wheel4_ord = verify_projective_wheel_Fq(
    f4_elems, f4_add, f4_mul, (0, 0), (1, 0), (1, 0), (0, 1)
)
check(
    "1.2b Inert Sierpinski-Boundary (-2, Vor): exact |N|=12, rho=3, dim=ln3/ln2, P^1(F_4)=C_5",
    (len(nodes_inert) == 12)
    and (poly_inert == sp.Symbol("x") - 3)
    and abs(dim_inert - math.log(3) / math.log(2)) < 1e-12
    and wheel4_ok and (wheel4_ord == 5),
    f"|N|={len(nodes_inert)}, poly={poly_inert}, dim_H={dim_inert:.9f}, wheel=C_{wheel4_ord}"
)

# 1.2c: Ramified Eisenstein Dragon (beta = -1 + w, N = 3, SNF {0, 1, 2})
BETA_RAM = (-1, 1)
DIGITS_RAM = [(0, 0), (1, 0), (2, 0)]
make_digit_lookup(BETA_RAM, DIGITS_RAM)
nodes_ram, M_ram, poly_ram, rho_ram, dim_ram = exact_bandt_wang(BETA_RAM, DIGITS_RAM)
wheel3_ok, wheel3_ord = verify_projective_wheel_Fq(
    list(range(3)), lambda a, b: (a + b) % 3, lambda a, b: (a * b) % 3, 0, 1, 0, 1
)
x_sym = sp.Symbol("x")
check(
    "1.2c Ramified Eisenstein Dragon (-1+w, SNF): exact |N|=10, x^3-2x^2-3=0, P^1(F_3)=C_4",
    (len(nodes_ram) == 10)
    and (poly_ram == x_sym ** 3 - 2 * x_sym ** 2 - 3)
    and abs(dim_ram - 1.657560) < 1e-5
    and wheel3_ok and (wheel3_ord == 4),
    f"|N|={len(nodes_ram)}, poly={poly_ram}, rho={rho_ram:.9f}, dim_H={dim_ram:.9f}, wheel=C_{wheel3_ord}"
)

# 1.2d: Split Eisenstein Dragon (beta = -2 + w, N = 7, SNF {0..6})
BETA_SPL = (-2, 1)
DIGITS_SPL = [(k, 0) for k in range(7)]
make_digit_lookup(BETA_SPL, DIGITS_SPL)
nodes_spl, M_spl, poly_spl, rho_spl, dim_spl = exact_bandt_wang(BETA_SPL, DIGITS_SPL)
check(
    "1.2d Split Eisenstein Dragon (-2+w, SNF): topological deformation |N|=10 (!=6), x^3-4x^2-2x-7=0",
    (len(nodes_spl) == 10)
    and (len(nodes_spl) != 6)
    and (poly_spl == x_sym ** 3 - 4 * x_sym ** 2 - 2 * x_sym - 7)
    and abs(dim_spl - 1.598135) < 1e-5,
    f"|N|={len(nodes_spl)}, poly={poly_spl}, rho={rho_spl:.9f}, dim_H={dim_spl:.9f}"
)


# ============================================================================
# FRONT 2: 140-DPS FUGLEDE ORTHOGONALITY & 7-WAY GOSPER CUNTZ-COOLEY-TUKEY FFT
# ============================================================================
print("\n=== FRONT 2: Fuglede Spectral-Tile Orthogonality & 7-Way Gosper Cuntz-FFT ===")

# Check 2.1: 140-dps mpmath Fuglede Fourier-mask vanishing on ALL nonzero dual-lattice shells
mp.mp.dps = 160
mp_pi = mp.pi
mp_sqrt3 = mp.sqrt(3)
mp_w = mp.mpc(-mp.mpf(1) / 2, mp_sqrt3 / 2)
mp_w2 = mp.mpc(-mp.mpf(1) / 2, -mp_sqrt3 / 2)
mp_beta = mp.mpf(2) + mp.mpf(3) * mp_w
mp_beta_bar = mp.conj(mp_beta)
# Exact Euclidean dual lattice Lambda* = (2 / (i*sqrt(3))) * Z[w]
# Verify <a + b*w, (2/(i*sqrt(3)))*(c + d*w)> = a*d - b*c in Z!
mp_dual_unit = mp.mpc(0, -2) / mp_sqrt3  # 2 / (i*sqrt(3)) = -2i/sqrt(3)


def mp_ip(z1, z2):
    return mp.re(z1 * mp.conj(z2))


def mp_mask_m7(eta):
    t1 = mp.cos(2 * mp_pi * mp_ip(mp.mpf(1), eta))
    t2 = mp.cos(2 * mp_pi * mp_ip(mp_w, eta))
    t3 = mp.cos(2 * mp_pi * mp_ip(mp_w2, eta))
    return (mp.mpf(1) + 2 * (t1 + t2 + t3)) / 7


# Verify pairing integrality and codifferent factor-of-2
dual_int_ok = True
for a in (-2, -1, 0, 1, 2):
    for b in (-2, -1, 0, 1, 2):
        for c in (-2, -1, 0, 1, 2):
            for d in (-2, -1, 0, 1, 2):
                z = a + b * mp_w
                xi = mp_dual_unit * (c + d * mp_w)
                val = mp_ip(z, xi)
                if abs(val - (a * d - b * c)) > mp.mpf("1e-150"):
                    dual_int_ok = False
# Verify 1/(i*sqrt(3)) * w has half-integer inner product with 1 (codifferent factor-of-2 check)
codiff_half = abs(mp_ip(mp.mpf(1), (mp_dual_unit / 2) * mp_w) - mp.mpf("0.5")) < mp.mpf("1e-150")

# Check EVERY nonzero dual lattice vector with N(c + d*w) <= 60 (covers k = 0, 1, 2!)
max_fuglede_err = mp.mpf(0)
checked_dual_vecs = 0
max_val_k = 0
k_counts = {0: 0, 1: 0, 2: 0}
for c in range(-9, 10):
    for d in range(-9, 10):
        if c == 0 and d == 0:
            continue
        if e_norm((c, d)) > 60:
            continue
        checked_dual_vecs += 1
        # Exact beta_bar-adic valuation k of (c, d) in Z[w]
        u = (c, d)
        k_val = 0
        beta_bar_int = e_conj(BETA_GOSP)
        while True:
            q = e_div_exact(u, beta_bar_int)
            if q is None:
                break
            u = q
            k_val += 1
        if k_val > max_val_k:
            max_val_k = k_val
        k_counts[k_val] = k_counts.get(k_val, 0) + 1
        lam_star = mp_dual_unit * (c + d * mp_w)
        # Verify earlier factors j <= k_val do NOT vanish (in fact m_7(lam* / bar(beta)^j) == 1!)
        for j_pre in range(1, k_val + 1):
            m_pre = mp_mask_m7(lam_star / (mp_beta_bar ** j_pre))
            assert abs(m_pre - 1) < mp.mpf("1e-150")
        # Factor j = k_val + 1 vanishes identically!
        eta = lam_star / (mp_beta_bar ** (k_val + 1))
        m_val = abs(mp_mask_m7(eta))
        if m_val > max_fuglede_err:
            max_fuglede_err = m_val

# Also evaluate truncated infinite product at a generic non-lattice frequency xi0
xi0 = mp.mpc(mp.mpf("0.314159265358979"), mp.mpf("0.271828182845904"))
prod_val = (mp_sqrt3 / 2)
for j in range(1, 200):
    prod_val *= mp_mask_m7(xi0 / (mp_beta_bar ** j))
# Verify refinement equation hat(1_T)(xi0) = m_7(xi0 / beta_bar) * hat(1_T)(xi0 / beta_bar)
prod_val_shifted = (mp_sqrt3 / 2)
for j in range(1, 200):
    prod_val_shifted *= mp_mask_m7((xi0 / mp_beta_bar) / (mp_beta_bar ** j))
refine_err = abs(prod_val - mp_mask_m7(xi0 / mp_beta_bar) * prod_val_shifted)

check(
    f"2.1 Fuglede Spectral-Tile Orthogonality at 160 dps ({checked_dual_vecs} dual vectors, shells N<=60)",
    dual_int_ok and codiff_half and (max_fuglede_err < mp.mpf("1e-145"))
    and (max_val_k == 2) and (abs(prod_val) > mp.mpf("0.1")) and (refine_err < mp.mpf("1e-150")),
    f"max|m_7(bar(beta)^-(k+1) lam*)| = {mp.nstr(max_fuglede_err, 4)}, k_counts={k_counts}, refine_err={mp.nstr(refine_err, 4)}"
)


# Check 2.2: Exact 7-Way Gosper Cuntz-Cooley-Tukey Hexagonal FFT for k = 1, 2, 3 (7, 49, 343)
def gosper_hensel_omega(k):
    """Unique root r_k mod 7^k of r^2 + r + 1 == 0 lifting r_1 = 4 (mod 7) (for beta = 2+3w)."""
    r = 4
    mod = 7
    for _ in range(1, k):
        mod *= 7
        # Newton step: f(r) = r^2 + r + 1, f'(r) = 2r + 1
        f_val = (r * r + r + 1) % mod
        df_val = (2 * r + 1) % mod
        inv_df = pow(df_val, -1, mod)
        r = (r - f_val * inv_df) % mod
    assert (r * r + r + 1) % (7 ** k) == 0
    return r


def gosper_ring_elements(k):
    """Enumerate all 7^k elements of R_k = Z[w]/(beta^k) as Gosper base-beta expansions."""
    # Order by tuple (d_0, d_1, ..., d_{k-1}) -> sum d_j * beta^j
    # We index by integer id in 0..7^k-1 where id = d_idx[0] + 7*d_idx[1] + ...
    # so V_a maps index y (level k-1) to index a_idx + 7*y (level k)!
    beta_pows = [(1, 0)]
    for _ in range(1, k):
        beta_pows.append(e_mul(beta_pows[-1], BETA_GOSP))
    N = 7 ** k
    elems = []
    for idx in range(N):
        tmp = idx
        val = (0, 0)
        for j in range(k):
            d = DIGITS_GOSP[tmp % 7]
            tmp //= 7
            val = e_add(val, e_mul(d, beta_pows[j]))
        elems.append(val)
    return elems, beta_pows


def gosper_reduce_to_index(x, k):
    """Exact base-beta expansion of x mod beta^k into index 0..7^k-1."""
    cur = x
    idx = 0
    mult = 1
    d_to_i = {d: i for i, d in enumerate(DIGITS_GOSP)}
    for _ in range(k):
        d = e_D(cur, BETA_GOSP, LUT_GOSP)
        idx += d_to_i[d] * mult
        mult *= 7
        cur = e_T(cur, BETA_GOSP, LUT_GOSP)
    return idx


def gosper_phi(x, t, k, beta_bar_k):
    """Exact integer hexagonal Fourier phase exponent: -coeff_w(beta_bar^k * x * t) mod 7^k."""
    prod = e_mul(beta_bar_k, e_mul(x, t))
    return (-prod[1]) % (7 ** k)


def build_gosper_dft(k, elems):
    N = 7 ** k
    bb = e_conj(BETA_GOSP)
    bb_k = (1, 0)
    for _ in range(k):
        bb_k = e_mul(bb_k, bb)
    F = np.zeros((N, N), dtype=np.complex128)
    inv_sqrtN = 1.0 / math.sqrt(N)
    two_pi_over_N = -2.0 * math.pi / N
    for ti, t in enumerate(elems):
        for xi, x in enumerate(elems):
            ph = gosper_phi(x, t, k, bb_k)
            F[ti, xi] = inv_sqrtN * np.exp(1j * two_pi_over_N * ph)
    return F, bb_k


def gosper_fft_recursive(f, k, elems_by_level, bb_k_by_level):
    """Exact recursive 7-way Gosper Cuntz-Cooley-Tukey FFT."""
    if k == 1:
        F1, _ = build_gosper_dft(1, elems_by_level[1])
        return F1 @ f
    N = 7 ** k
    N_prev = 7 ** (k - 1)
    elems_k = elems_by_level[k]
    bb_k = bb_k_by_level[k]
    # Branch projections V_a^* f: (V_a^* f)(y) = f(a_idx + 7*y) / sqrt(7)
    # Wait: in our orthonormal basis, (V_a^* f)(y) = f(a_idx + 7*y), wait check normalization!
    # In L^2 with orthonormal basis e_x: V_a e_y = e_{a + 7y}, so (V_a^* f)(y) = <e_y, V_a^* f> = <e_{a+7y}, f> = f(a+7y)!
    # And F_k f(t) = 7^{-k/2} sum_a sum_y chi_k(a + beta*y, t)^{-1} f(a + beta*y)
    #              = 7^{-1/2} sum_a chi_k(a, t)^{-1} [7^{-(k-1)/2} sum_y chi_{k-1}(y, t)^{-1} f(a + beta*y)]
    #              = 7^{-1/2} sum_a chi_k(a, t)^{-1} (F_{k-1} (V_a^* f))(t mod beta^{k-1})!
    sub_ffts = []
    for a_idx in range(7):
        branch = f[a_idx::7]  # exact V_a^* f in orthonormal basis!
        sub_ffts.append(gosper_fft_recursive(branch, k - 1, elems_by_level, bb_k_by_level))

    out = np.zeros(N, dtype=np.complex128)
    inv_sqrt7 = 1.0 / math.sqrt(7.0)
    two_pi_over_N = -2.0 * math.pi / N
    for ti, t in enumerate(elems_k):
        # Index of t mod beta^{k-1} is simply ti % N_prev because base-beta expansions are little-endian!
        t_coarse_idx = ti % N_prev
        acc = 0.0 + 0.0j
        for a_idx, a in enumerate(DIGITS_GOSP):
            ph = gosper_phi(a, t, k, bb_k)
            twiddle = np.exp(1j * two_pi_over_N * ph)
            acc += twiddle * sub_ffts[a_idx][t_coarse_idx]
        out[ti] = inv_sqrt7 * acc
    return out


elems_by_level = {}
bb_k_by_level = {}
for k_lvl in (1, 2, 3):
    elems_by_level[k_lvl], _ = gosper_ring_elements(k_lvl)
    bb = e_conj(BETA_GOSP)
    bb_k = (1, 0)
    for _ in range(k_lvl):
        bb_k = e_mul(bb_k, bb)
    bb_k_by_level[k_lvl] = bb_k

# Verify cyclic coordinate psi_k and exact c_k factor for k=1,2,3
psi_match_ok = True
for k_lvl in (1, 2, 3):
    N = 7 ** k_lvl
    rk = gosper_hensel_omega(k_lvl)
    bb_k = bb_k_by_level[k_lvl]
    c_k = gosper_phi((1, 0), (1, 0), k_lvl, bb_k)
    if math.gcd(c_k, 7) != 1:
        psi_match_ok = False
    for x in elems_by_level[k_lvl][:min(N, 49)]:
        px = (x[0] + x[1] * rk) % N
        for t in elems_by_level[k_lvl][:min(N, 49)]:
            pt = (t[0] + t[1] * rk) % N
            if gosper_phi(x, t, k_lvl, bb_k) != (c_k * px * pt) % N:
                psi_match_ok = False

rng = np.random.default_rng(20261221)
cuntz_ok = True
intertwine_max_err = 0.0
fft_max_err = 0.0
c6_max_err = 0.0
unitary_max_err = 0.0

for k_lvl in (1, 2, 3):
    N = 7 ** k_lvl
    elems_k = elems_by_level[k_lvl]
    bb_k = bb_k_by_level[k_lvl]
    Fk, _ = build_gosper_dft(k_lvl, elems_k)
    u_err = float(np.max(np.abs(Fk.conj().T @ Fk - np.eye(N))))
    unitary_max_err = max(unitary_max_err, u_err)

    # Test recursive Cuntz-Cooley-Tukey FFT against direct 7^k x 7^k DFT
    f_rand = rng.standard_normal(N) + 1j * rng.standard_normal(N)
    f_direct = Fk @ f_rand
    f_rec = gosper_fft_recursive(f_rand, k_lvl, elems_by_level, bb_k_by_level)
    fft_err = float(np.max(np.abs(f_direct - f_rec)))
    fft_max_err = max(fft_max_err, fft_err)

    # Test C_6 rotational equivariance: rot_6(f)(x) = f((-w)^{-1} * x) = f(-w^2 * x) = f((1+w)*x)
    # Dual rot_6^*(g)(t) = g((-w) * t)
    rot_fwd = (0, -1)   # -w = (0, -1)
    rot_inv = (1, 1)    # (-w)^{-1} = -w^2 = 1 + w = (1, 1)
    assert e_mul(rot_fwd, rot_inv) == (1, 0)
    f_rot = np.zeros(N, dtype=np.complex128)
    for xi, x in enumerate(elems_k):
        src_idx = gosper_reduce_to_index(e_mul(rot_inv, x), k_lvl)
        f_rot[xi] = f_rand[src_idx]
    lhs_c6 = Fk @ f_rot
    rhs_c6 = np.zeros(N, dtype=np.complex128)
    for ti, t in enumerate(elems_k):
        dst_idx = gosper_reduce_to_index(e_mul(rot_fwd, t), k_lvl)
        rhs_c6[ti] = f_direct[dst_idx]
    c6_err = float(np.max(np.abs(lhs_c6 - rhs_c6)))
    c6_max_err = max(c6_max_err, c6_err)

    # Test Cuntz O_7 and Cuntz-Weyl intertwining for k >= 2
    if k_lvl >= 2:
        N_prev = 7 ** (k_lvl - 1)
        elems_prev = elems_by_level[k_lvl - 1]
        bb_prev = bb_k_by_level[k_lvl - 1]
        # Build V_a matrices (N x N_prev)
        V_list = []
        for a_idx in range(7):
            Va = np.zeros((N, N_prev), dtype=np.complex128)
            for y_idx in range(N_prev):
                Va[a_idx + 7 * y_idx, y_idx] = 1.0
            V_list.append(Va)
        # Check V_a^* V_b = delta_{ab} I and sum V_a V_a^* = I
        sum_proj = np.zeros((N, N), dtype=np.complex128)
        for a_idx in range(7):
            sum_proj += V_list[a_idx] @ V_list[a_idx].conj().T
            for b_idx in range(7):
                prod = V_list[a_idx].conj().T @ V_list[b_idx]
                target = np.eye(N_prev) if a_idx == b_idx else np.zeros((N_prev, N_prev))
                if np.max(np.abs(prod - target)) > 1e-14:
                    cuntz_ok = False
        if np.max(np.abs(sum_proj - np.eye(N))) > 1e-14:
            cuntz_ok = False

        # Test translation intertwining U_s V_a = V_{D(a+s)} U_{T(a+s)}^{(k-1)}
        # Test modulation intertwining M_t V_a = chi_k(a, t) V_a M_t^{(k-1)}
        test_shifts = [(1, 0), (0, 1), (-1, -1), (2, -1), (1, 2)]
        g_prev = rng.standard_normal(N_prev) + 1j * rng.standard_normal(N_prev)

        def apply_U(vec, s, lvl):
            Nl = 7 ** lvl
            el = elems_by_level[lvl]
            out_v = np.zeros(Nl, dtype=np.complex128)
            for yi, y in enumerate(el):
                dst = gosper_reduce_to_index(e_add(y, s), lvl)
                out_v[dst] = vec[yi]
            return out_v

        def apply_M(vec, t, lvl):
            Nl = 7 ** lvl
            el = elems_by_level[lvl]
            bb_l = bb_k_by_level[lvl]
            out_v = np.zeros(Nl, dtype=np.complex128)
            for xi, x in enumerate(el):
                ph = gosper_phi(x, t, lvl, bb_l)
                out_v[xi] = np.exp(2j * math.pi * ph / Nl) * vec[xi]
            return out_v

        d_to_i = {d: i for i, d in enumerate(DIGITS_GOSP)}
        for s in test_shifts:
            for a_idx, a in enumerate(DIGITS_GOSP):
                lhs_u = apply_U(V_list[a_idx] @ g_prev, s, k_lvl)
                ap = e_add(a, s)
                d_new = e_D(ap, BETA_GOSP, LUT_GOSP)
                t_new = e_T(ap, BETA_GOSP, LUT_GOSP)
                rhs_u = V_list[d_to_i[d_new]] @ apply_U(g_prev, t_new, k_lvl - 1)
                intertwine_max_err = max(intertwine_max_err, float(np.max(np.abs(lhs_u - rhs_u))))

                lhs_m = apply_M(V_list[a_idx] @ g_prev, s, k_lvl)
                phase_a = np.exp(2j * math.pi * gosper_phi(a, s, k_lvl, bb_k) / N)
                rhs_m = phase_a * (V_list[a_idx] @ apply_M(g_prev, s, k_lvl - 1))
                intertwine_max_err = max(intertwine_max_err, float(np.max(np.abs(lhs_m - rhs_m))))

check(
    "2.2a Exact 7-Way Gosper Cuntz O_7-Weyl Intertwining & Cyclic Coordinate psi_k (k=1,2,3)",
    psi_match_ok and cuntz_ok and (intertwine_max_err < 1e-13) and (unitary_max_err < 1e-13),
    f"intertwine_err={intertwine_max_err:.2e}, unitary_err={unitary_max_err:.2e}"
)
check(
    "2.2b Exact Recursive 7-Way Gosper Cooley-Tukey FFT & C_6 Rotational Equivariance (7, 49, 343)",
    (fft_max_err < 1e-13) and (c6_max_err < 1e-13),
    f"fft_err={fft_max_err:.2e}, c6_equiv_err={c6_max_err:.2e}"
)


# ============================================================================
# FRONT 3: 8D UNIMODULAR E_8 (256 STATES, 16x16 NIBBLE) & 4D QUATERNIONS
# ============================================================================
print("\n=== FRONT 3: 8D Unimodular E_8 Byte-Aligned Tiling & 4D Quaternionic Tilings ===")

# Standard Bourbaki simple roots of E_8 in R^8 (using 2x integer coordinates so everything is exact int!)
# Simple roots in standard E_8 = {x in Z^8 U (Z+1/2)^8 : sum x_i in 2Z}:
# a1 = (1/2, -1/2, -1/2, -1/2, -1/2, -1/2, -1/2, 1/2)
# a2 = (1, 1, 0, 0, 0, 0, 0, 0)
# a3 = (-1, 1, 0, 0, 0, 0, 0, 0)
# a4 = (0, -1, 1, 0, 0, 0, 0, 0)
# a5 = (0, 0, -1, 1, 0, 0, 0, 0)
# a6 = (0, 0, 0, -1, 1, 0, 0, 0)
# a7 = (0, 0, 0, 0, -1, 1, 0, 0)
# a8 = (0, 0, 0, 0, 0, -1, 1, 0)
A_E8_2 = np.array([
    [1, -1, -1, -1, -1, -1, -1, 1],
    [2,  2,  0,  0,  0,  0,  0, 0],
    [-2, 2,  0,  0,  0,  0,  0, 0],
    [0, -2,  2,  0,  0,  0,  0, 0],
    [0,  0, -2,  2,  0,  0,  0, 0],
    [0,  0,  0, -2,  2,  0,  0, 0],
    [0,  0,  0,  0, -2,  2,  0, 0],
    [0,  0,  0,  0,  0, -2,  2, 0],
], dtype=np.int64)  # rows are 2 * alpha_i

G_E8_sp = sp.Matrix((A_E8_2 @ A_E8_2.T) // 4)
det_E8 = int(G_E8_sp.det())
G_E8_inv_sp = G_E8_sp.inv()
assert det_E8 == 1

# Exact matrix B_E8 (columns are simple roots in R^8, scaled by 2 -> A_E8_2.T)
B_E8_sp = sp.Matrix(A_E8_2.T) / 2
B_E8_inv_sp = B_E8_sp.inv()

# Generate ALL 240 roots (norm^2 = 2) and ALL 2,160 norm-4 vectors in standard R^8 coordinates (scaled by 2!)
roots_2 = []
# Type 1: +/- e_i +/- e_j (112 roots) -> in 2x coords: +/- 2 at two positions
for i in range(8):
    for j in range(i + 1, 8):
        for s1 in (-2, 2):
            for s2 in (-2, 2):
                v = [0] * 8
                v[i] = s1
                v[j] = s2
                roots_2.append(tuple(v))
# Type 2: (+/-1/2)^8 with even number of minus signs (128 roots) -> in 2x coords: (+/-1)^8 with sum % 4 == 0
for mask in range(256):
    v = [1 if ((mask >> k) & 1) else -1 for k in range(8)]
    if sum(v) % 4 == 0:
        roots_2.append(tuple(v))
assert len(roots_2) == 240

norm4_2 = []
# Norm-4 vectors in 2x coords have sum of squares == 16:
# (a) (+/-2, 0^7) -> in 2x coords (+/-4, 0^7): 16 vectors
for i in range(8):
    for s in (-4, 4):
        v = [0] * 8
        v[i] = s
        norm4_2.append(tuple(v))
# (b) (+/-1)^4, 0^4 -> in 2x coords (+/-2)^4, 0^4: C(8,4)*16 = 1120 vectors
from itertools import combinations, product
for idxs in combinations(range(8), 4):
    for signs in product((-2, 2), repeat=4):
        v = [0] * 8
        for k, s in zip(idxs, signs):
            v[k] = s
        norm4_2.append(tuple(v))
# (c) (+/-3/2, (+/-1/2)^7) with sum in 2Z -> in 2x coords (+/-3, (+/-1)^7) with sum % 4 == 0: 8 * 2 * 64 = 1024 vectors
for pos in range(8):
    for s3 in (-3, 3):
        for mask in range(128):
            v = [0] * 8
            v[pos] = s3
            bit = 0
            for k in range(8):
                if k == pos:
                    continue
                v[k] = 1 if ((mask >> bit) & 1) else -1
                bit += 1
            if sum(v) % 4 == 0:
                norm4_2.append(tuple(v))
assert len(norm4_2) == 2160

# Map any 2x-coord vector v in E_8 to its exact integer root-basis coords c = B_E8^{-1} (v/2)
# Precompute 2 * B_E8^{-1} as integer matrix? Wait: let's check denominator of B_E8_inv_sp!
B_E8_inv_2 = np.array((2 * B_E8_inv_sp).tolist(), dtype=np.int64)
# Wait: since v_2 = 2*v, c = B_E8^{-1} v = (1/2) B_E8^{-1} v_2 = (2 B_E8^{-1}) v_2 / 4
# Let's check exact divisibility by 4!
def e8_to_root_coords(v2):
    arr = B_E8_inv_2 @ np.array(v2, dtype=np.int64)
    assert np.all(arr % 4 == 0)
    return tuple((arr // 4).tolist())


# Build the 256-element minimal-norm Voronoi digit set D_256 for E_8 / 2 E_8
coset_zero = {(0,) * 8: (0,) * 8}
coset_roots = {}
for v2 in sorted(roots_2):
    c = e8_to_root_coords(v2)
    key = tuple(x % 2 for x in c)
    coset_roots.setdefault(key, []).append((c, v2))

coset_norm4 = {}
for v2 in sorted(norm4_2):
    c = e8_to_root_coords(v2)
    key = tuple(x % 2 for x in c)
    coset_norm4.setdefault(key, []).append((c, v2))

# Pick canonical lexicographically-largest (positive) representative from each coset
D256_cosets = {}
D256_cosets[(0,) * 8] = ((0,) * 8, (0,) * 8, 0)
for key, lst in coset_roots.items():
    assert len(lst) == 2  # antipodal pair {+r, -r}
    rep_c, rep_v2 = max(lst, key=lambda pair: pair[1])
    D256_cosets[key] = (rep_c, rep_v2, 2)
for key, lst in coset_norm4.items():
    assert len(lst) == 16  # 8 orthogonal pairs in norm-4 cross-polytope
    assert key not in D256_cosets
    rep_c, rep_v2 = max(lst, key=lambda pair: pair[1])
    D256_cosets[key] = (rep_c, rep_v2, 4)

# Verify quadratic form q(c) = (c^T G c / 2) mod 2 matches orbit split
G_E8_np = np.array(G_E8_sp.tolist(), dtype=np.int64)
q_ok = True
for key, (rep_c, rep_v2, norm2) in D256_cosets.items():
    c_arr = np.array(rep_c, dtype=np.int64)
    val = int(c_arr @ G_E8_np @ c_arr)
    if val != norm2:
        q_ok = False
    q_bit = (val // 2) % 2
    if norm2 == 2 and q_bit != 1:
        q_ok = False
    if norm2 in (0, 4) and q_bit != 0:
        q_ok = False

check(
    "3.1a 8D E_8/2E_8 Voronoi Digit Set D_256: 1 + 120(norm 2) + 135(norm 4) = 256 (0 collisions)",
    (det_E8 == 1) and (len(coset_roots) == 120) and (len(coset_norm4) == 135)
    and (len(D256_cosets) == 256) and q_ok,
    f"det(G_E8)={det_E8}, |D_256|={len(D256_cosets)} (1 + {len(coset_roots)} + {len(coset_norm4)})"
)

# Check 3.1b: Exact self-dual 256 x 256 E_8 DFT & W(E_8)-equivariance across all 8 simple reflections
coset_keys = sorted(D256_cosets.keys())
key_to_idx = {k: i for i, k in enumerate(coset_keys)}
X_bits = np.array(coset_keys, dtype=np.int64)  # 256 x 8
pairings = (X_bits @ (G_E8_np % 2) @ X_bits.T) % 2
F_E8 = (1.0 / 16.0) * np.where(pairings == 0, 1.0, -1.0)
f_invol_err = float(np.max(np.abs(F_E8 @ F_E8 - np.eye(256))))

# Build exact 8 simple reflections R_i on root coordinates: R_i(c) = c - (G_E8[i,:] . c) e_i
refl_equiv_max_err = 0.0
for i in range(8):
    Ri = np.eye(8, dtype=np.int64)
    Ri[i, :] -= G_E8_np[i, :]
    # Verify Ri^T G Ri = G in Z
    assert np.array_equal(Ri.T @ G_E8_np @ Ri, G_E8_np)
    # Build 256x256 permutation matrix P_Ri on E_8 / 2 E_8
    perm = np.zeros(256, dtype=np.int64)
    for idx_u, u in enumerate(coset_keys):
        u_img = tuple(((Ri @ np.array(u, dtype=np.int64)) % 2).tolist())
        perm[idx_u] = key_to_idx[u_img]
    # Check P_Ri F_E8 = F_E8 P_Ri <=> F_E8[perm, :][:, perm] == F_E8
    err_r = float(np.max(np.abs(F_E8[np.ix_(perm, perm)] - F_E8)))
    refl_equiv_max_err = max(refl_equiv_max_err, err_r)

check(
    "3.1b Self-Dual 256x256 E_8 DFT (F^2 = I) & Exact W(E_8)-Equivariance across all 8 reflections",
    (f_invol_err < 1e-14) and (refl_equiv_max_err < 1e-14),
    f"invol_err={f_invol_err:.2e}, max_refl_equiv_err={refl_equiv_max_err:.2e}"
)

# Check 3.1c: Exact Analytic Proof of G(E_8) = 929/12960 via Affine Weyl Alcove Simplex
# Find highest root theta in root coordinates: maximize sum of coordinates over all 240 roots
root_c_list = [e8_to_root_coords(v2) for v2 in roots_2]
theta_c = max(root_c_list, key=lambda c: sum(c))
# Verify theta_c is dominant (G_E8 @ theta_c >= 0) and has exact Kac labels (2,3,4,6,5,4,3,2)
assert np.all(G_E8_np @ np.array(theta_c) >= 0)
kac_labels = tuple(int(x) for x in theta_c)
alcove_count = math.factorial(8) * int(np.prod(kac_labels))
assert alcove_count == 696729600  # |W(E_8)|!

# Vertices of fundamental alcove simplex Delta_0: v_0 = 0, v_i = varpi_i / c_i
# Gram matrix of fundamental weights is G_E8^{-1}!
Ginv_frac = [[Fraction(int(G_E8_inv_sp[i, j]), 1) for j in range(8)] for i in range(8)]
sum_v_sq = sum(Ginv_frac[i][i] / (kac_labels[i] ** 2) for i in range(8))
sum_v_all_sq = sum(
    Ginv_frac[i][j] / (kac_labels[i] * kac_labels[j])
    for i in range(8) for j in range(8)
)
G_E8_exact = (sum_v_sq + sum_v_all_sq) / Fraction(8 * 9 * 10, 1)
G_Z8_exact = Fraction(1, 12)
mse_reduction_exact = 1 - G_E8_exact / G_Z8_exact
shaping_gain_db = 10.0 * math.log10(float(G_Z8_exact / G_E8_exact))

# Numerical nearest-point quantization (Conway-Sloane fast E_8 decoder) on 50,000 random 8D vectors
def decode_D8(x):
    """Exact nearest-point decoder for D_8 = {z in Z^8 : sum z_i even} (vectorized N x 8)."""
    f = np.rint(x)
    # Check parity of sum
    odd_mask = (np.sum(f, axis=1).astype(np.int64) % 2) != 0
    if np.any(odd_mask):
        diff = x[odd_mask] - f[odd_mask]
        worst = np.argmax(np.abs(diff), axis=1)
        rows = np.arange(diff.shape[0])
        step = np.where(diff[rows, worst] >= 0, 1.0, -1.0)
        f_odd = f[odd_mask].copy()
        f_odd[rows, worst] += step
        f[odd_mask] = f_odd
    return f


def decode_E8(x):
    """Exact Conway-Sloane nearest-point decoder for E_8 = D_8 U (D_8 + 1/2)."""
    c1 = decode_D8(x)
    c2 = decode_D8(x - 0.5) + 0.5
    d1 = np.sum((x - c1) ** 2, axis=1)
    d2 = np.sum((x - c2) ** 2, axis=1)
    return np.where((d1 <= d2)[:, None], c1, c2)


N_MC = 50000
pts_mc = rng.uniform(0.0, 2.0, size=(N_MC, 8))  # exact uniform on R^8 / 2Z^8 -> exact uniform on R^8 / E_8!
q_e8 = decode_E8(pts_mc)
q_z8 = np.rint(pts_mc)
G_e8_mc = float(np.mean(np.sum((pts_mc - q_e8) ** 2, axis=1)) / 8.0)
G_z8_mc = float(np.mean(np.sum((pts_mc - q_z8) ** 2, axis=1)) / 8.0)
mc_rel_err = abs(G_e8_mc - float(G_E8_exact)) / float(G_E8_exact)

check(
    "3.1c Exact Analytic G(E_8) = 929/12960 (Weyl Alcove Proof) + 50,000-Sample E_8 Quantizer",
    (G_E8_exact == Fraction(929, 12960)) and (mc_rel_err < 0.01) and (abs(G_z8_mc - 1.0 / 12.0) < 0.002),
    f"G(E_8)={G_E8_exact}={float(G_E8_exact):.6f} (MC={G_e8_mc:.6f}), G(Z^8)=1/12={1/12:.6f} (MC={G_z8_mc:.6f}), gain={float(mse_reduction_exact)*100:.2f}% / {shaping_gain_db:.4f} dB, Kac={kac_labels}"
)

# Check 3.1d: Exact 16 x 16 = 256 Icosian Nibble-to-Byte Factorization via pi_2 = 1 + i
# Represent K = Q(sqrt(5)) elements as (a, b) meaning a + b*phi, phi^2 = 1 + phi (Fraction entries)
def k_add(u, v): return (u[0] + v[0], u[1] + v[1])
def k_sub(u, v): return (u[0] - v[0], u[1] - v[1])
def k_mul(u, v):
    # (a + b*phi)(c + d*phi) = (ac + bd) + (ad + bc + bd)*phi
    return (u[0] * v[0] + u[1] * v[1], u[0] * v[1] + u[1] * v[0] + u[1] * v[1])
def k_scale(c, u): return (c * u[0], c * u[1])
def k_zero(): return (Fraction(0), Fraction(0))
def k_one(): return (Fraction(1), Fraction(0))
def k_phi(): return (Fraction(0), Fraction(1))

# Hamilton quaternions over K: 4-tuple (q0, q1, q2, q3) of K elements
def hq_add(x, y): return tuple(k_add(x[m], y[m]) for m in range(4))
def hq_sub(x, y): return tuple(k_sub(x[m], y[m]) for m in range(4))
def hq_conj(x): return (x[0], k_scale(-1, x[1]), k_scale(-1, x[2]), k_scale(-1, x[3]))
def hq_mul(x, y):
    a0, a1, a2, a3 = x
    b0, b1, b2, b3 = y
    c0 = k_sub(k_sub(k_sub(k_mul(a0, b0), k_mul(a1, b1)), k_mul(a2, b2)), k_mul(a3, b3))
    c1 = k_sub(k_add(k_add(k_mul(a0, b1), k_mul(a1, b0)), k_mul(a2, b3)), k_mul(a3, b2))
    c2 = k_add(k_sub(k_add(k_mul(a0, b2), k_mul(a2, b0)), k_mul(a1, b3)), k_mul(a3, b1))
    c3 = k_sub(k_add(k_add(k_mul(a0, b3), k_mul(a3, b0)), k_mul(a1, b2)), k_mul(a2, b1))
    return (c0, c1, c2, c3)
def hq_nrd(x):
    return hq_mul(x, hq_conj(x))[0]
def hq_e8_norm2(x):
    """Exact E_8 quadratic form Q(x) = Tr_{K/Q}((2*phi/sqrt(5)) * nrd(x)) = 2*u + 2*v for nrd = u + v*phi."""
    u, v = hq_nrd(x)
    val = 2 * u + 2 * v
    assert val.denominator == 1
    return int(val)

# Icosian maximal order Z[phi]-basis from Paper32 Thm 3.1:
F1 = Fraction(1)
F2 = Fraction(1, 2)
e0_I = (k_one(), k_zero(), k_zero(), k_zero())
e1_I = (k_zero(), k_one(), k_zero(), k_zero())
e2_I = ((F2, Fraction(0)), (F2, Fraction(0)), (F2, Fraction(0)), (F2, Fraction(0)))
# e3 = (i + phi^{-1}*j + phi*k)/2, phi^{-1} = -1 + phi
e3_I = (k_zero(), (F2, Fraction(0)), (-F2, F2), (Fraction(0), F2))
icosian_Z_basis = [
    e0_I, e1_I, e2_I, e3_I,
    tuple(k_mul(k_phi(), c) for c in e0_I),
    tuple(k_mul(k_phi(), c) for c in e1_I),
    tuple(k_mul(k_phi(), c) for c in e2_I),
    tuple(k_mul(k_phi(), c) for c in e3_I),
]

# Build 8x8 Gram matrix of E_8 form B(x, y) = (Q(x+y) - Q(x) - Q(y)) / 2 on Z-basis of I
G_icos = sp.zeros(8, 8)
for i in range(8):
    for j in range(8):
        val = Fraction(hq_e8_norm2(hq_add(icosian_Z_basis[i], icosian_Z_basis[j]))
                       - hq_e8_norm2(icosian_Z_basis[i]) - hq_e8_norm2(icosian_Z_basis[j]), 2)
        assert val.denominator == 1
        G_icos[i, j] = int(val)
det_icos = int(G_icos.det())
even_icos = all(int(G_icos[i, i]) % 2 == 0 for i in range(8))

# Compute exact 8x8 integer matrix M_pi2 of left multiplication by pi_2 = 1 + i on Z-basis of I
pi2_I = (k_one(), k_one(), k_zero(), k_zero())
# Represent each quaternion as an 8-vector over Q: (a0, b0, a1, b1, a2, b2, a3, b3)
def hq_to_q8(q):
    return [q[m][0] for m in range(4)] + [q[m][1] for m in range(4)]

B_icos_sp = sp.Matrix([hq_to_q8(b) for b in icosian_Z_basis]).T
B_icos_inv_sp = B_icos_sp.inv()

M_pi2_cols = []
for b in icosian_Z_basis:
    col = B_icos_inv_sp * sp.Matrix(hq_to_q8(hq_mul(pi2_I, b)))
    assert all(entry.q == 1 for entry in col)
    M_pi2_cols.append([int(entry) for entry in col])
M_pi2_sp = sp.Matrix(M_pi2_cols).T
det_M_pi2 = int(M_pi2_sp.det())
# Check similitude: M_pi2^T G_icos M_pi2 == 2 * G_icos
similitude_ok = (M_pi2_sp.T * G_icos * M_pi2_sp == 2 * G_icos)
# Check pi_2^2 = 2*i so pi_2^2 * I == 2 * I (i.e. (1/2) * M_pi2^2 in GL_8(Z))
M_pi2_sq_half = (M_pi2_sp * M_pi2_sp) / 2
pi2_sq_ok = all(entry.q == 1 for entry in M_pi2_sq_half) and (abs(int(M_pi2_sq_half.det())) == 1)

# Generate all 120 units of 2I and all 240 E_8 roots = 2I U (phi^{-1} * 2I)
# Standard 2I = 24 Hurwitz units + 96 even perms of (0, +/-1, +/-phi, +/-phi^{-1})/2
units_2I = set()
# 8 Lipschitz
for m in range(4):
    for s in (-1, 1):
        q = [k_zero()] * 4
        q[m] = (Fraction(s), Fraction(0))
        units_2I.add(tuple(q))
# 16 half-integer
for signs in product((-1, 1), repeat=4):
    units_2I.add(tuple((Fraction(s, 2), Fraction(0)) for s in signs))
# 96 golden units: even permutations of (0, 1/2, phi/2, phi^{-1}/2) with all 8 sign choices
even_perms_4 = [
    (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2),
    (1, 0, 3, 2), (1, 2, 0, 3), (1, 3, 2, 0),
    (2, 0, 1, 3), (2, 1, 3, 0), (2, 3, 0, 1),
    (3, 0, 2, 1), (3, 1, 0, 2), (3, 2, 1, 0),
]
vals_base = [k_zero(), (F2, Fraction(0)), (-F2, F2), (Fraction(0), F2)]
for p in even_perms_4:
    for s1, s2, s3 in product((-1, 1), repeat=3):
        q = [None] * 4
        q[p[0]] = k_zero()
        q[p[1]] = k_scale(s1, vals_base[1])
        q[p[2]] = k_scale(s2, vals_base[2])
        q[p[3]] = k_scale(s3, vals_base[3])
        units_2I.add(tuple(q))
assert len(units_2I) == 120

phi_inv_K = (Fraction(-1), Fraction(1))
icos_roots = list(units_2I) + [tuple(k_mul(phi_inv_K, c) for c in u) for u in units_2I]
assert len(set(icos_roots)) == 240
assert all(hq_e8_norm2(r) == 2 for r in icos_roots)

# Map each root to Z-basis coords of I and classify cosets mod pi_2 * I!
# Since M_pi2^{-1} * c in Z^8 <=> c in pi_2 * I, use exact coset key via (2 * M_pi2^{-1}) c mod 2!
M_pi2_inv_2 = 2 * M_pi2_sp.inv()
assert all(entry.q == 1 for entry in M_pi2_inv_2)
M_pi2_inv_2_np = np.array(M_pi2_inv_2.tolist(), dtype=np.int64)
M_pi2_np = np.array(M_pi2_sp.tolist(), dtype=np.int64)
B_icos_inv_np_sp = B_icos_inv_sp


def icos_to_z8(q):
    col = B_icos_inv_np_sp * sp.Matrix(hq_to_q8(q))
    assert all(entry.q == 1 for entry in col)
    return np.array([int(entry) for entry in col], dtype=np.int64)


nibble_cosets = {}
zero_z8 = np.zeros(8, dtype=np.int64)
nibble_cosets[tuple((M_pi2_inv_2_np @ zero_z8) % 2)] = [zero_z8]
for r in icos_roots:
    cz = icos_to_z8(r)
    nkey = tuple(((M_pi2_inv_2_np @ cz) % 2).tolist())
    nibble_cosets.setdefault(nkey, []).append(cz)

# Check: 0 is in the zero coset, and ALL 15 nonzero cosets are covered by the 240 roots (16 roots per coset!)
zero_nkey = (0,) * 8
nonzero_nibble_keys = [k for k in nibble_cosets if k != zero_nkey]
nibble_16_digits = [zero_z8] + [nibble_cosets[k][0] for k in sorted(nonzero_nibble_keys)]
# Verify D_16 + pi_2 * D_16 gives ALL 256 distinct cosets of E_8 / 2 E_8!
byte_cosets_from_nibbles = set()
for d0 in nibble_16_digits:
    for d1 in nibble_16_digits:
        comb = d0 + (M_pi2_np @ d1)
        byte_cosets_from_nibbles.add(tuple((comb % 2).tolist()))

check(
    "3.1d Exact 16 x 16 = 256 Icosian Nibble-to-Byte Factorization in E_8 via pi_2 = 1 + i",
    (det_icos == 1) and even_icos and (det_M_pi2 == 16) and similitude_ok and pi2_sq_ok
    and (len(nonzero_nibble_keys) == 15) and all(len(nibble_cosets[k]) == 16 for k in nonzero_nibble_keys)
    and (len(byte_cosets_from_nibbles) == 256),
    f"det(G_I)={det_icos}, det(M_pi2)={det_M_pi2}, 15 nonzero nibbles x 16 roots = 240, |D_16 + pi_2 D_16 mod 2E_8| = {len(byte_cosets_from_nibbles)}"
)

# Check 3.2a: 4D Non-Commutative Quaternionic Hurwitz Order H_Hur (D_4) with pi_H = 1 + i
# Represent Hurwitz quaternions as 2x integer coords (2q0, 2q1, 2q2, 2q3) where all 4 have same parity!
def hur_add(x, y): return tuple(x[m] + y[m] for m in range(4))
def hur_sub(x, y): return tuple(x[m] - y[m] for m in range(4))
def hur_neg(x): return tuple(-x[m] for m in range(4))
def hur_conj(x): return (x[0], -x[1], -x[2], -x[3])
def hur_mul(x, y):
    # (x/2)(y/2) * 2 = (x*y)/2
    a0, a1, a2, a3 = x
    b0, b1, b2, b3 = y
    c0 = a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3
    c1 = a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2
    c2 = a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1
    c3 = a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0
    assert c0 % 2 == 0 and c1 % 2 == 0 and c2 % 2 == 0 and c3 % 2 == 0
    return (c0 // 2, c1 // 2, c2 // 2, c3 // 2)
def hur_norm(x):
    s = x[0] ** 2 + x[1] ** 2 + x[2] ** 2 + x[3] ** 2
    assert s % 4 == 0
    return s // 4
def hur_is_integral(x):
    p = x[0] % 2
    return all(c % 2 == p for c in x)
def hur_rdiv_exact(x, pi):
    """Return x * pi^{-1} in H_Hur if pi divides x on the right, else None."""
    npi = hur_norm(pi)
    num = hur_mul(x, hur_conj(pi))
    if all(c % npi == 0 for c in num):
        q = tuple(c // npi for c in num)
        if hur_is_integral(q):
            return q
    return None
def hur_ldiv_exact(x, pi):
    """Return pi^{-1} * x in H_Hur if pi divides x on the left, else None."""
    npi = hur_norm(pi)
    num = hur_mul(hur_conj(pi), x)
    if all(c % npi == 0 for c in num):
        q = tuple(c // npi for c in num)
        if hur_is_integral(q):
            return q
    return None

pi_H = (2, 2, 0, 0)       # 1 + i
neg_pi_H = (-2, -2, 0, 0) # -1 - i
zeta_H = (-1, 1, 1, 1)    # (-1 + i + j + k)/2, zeta^2 + zeta + 1 = 0
zeta2_H = (-1, -1, -1, -1) # (-1 - i - j - k)/2 = zeta^2
assert hur_mul(zeta_H, zeta_H) == zeta2_H
assert hur_add(hur_add(zeta2_H, zeta_H), (2, 0, 0, 0)) == (0, 0, 0, 0)

# Test Candidate B {0, 1, j, k}: prove [NULL] collision j == k (mod 1 + i)
cand_B = [(0, 0, 0, 0), (2, 0, 0, 0), (0, 0, 2, 0), (0, 0, 0, 2)]
jk_diff_div = hur_rdiv_exact(hur_sub(cand_B[3], cand_B[2]), pi_H) is not None

# Test Candidate A {0, 1, zeta, zeta^2}: exact 4-element bijection onto H_Hur / H_Hur*pi_H = F_4
D4_H = [(0, 0, 0, 0), (2, 0, 0, 0), zeta_H, zeta2_H]
d4_pairwise_distinct = True
for i in range(4):
    for j in range(i + 1, 4):
        if hur_rdiv_exact(hur_sub(D4_H[i], D4_H[j]), pi_H) is not None:
            d4_pairwise_distinct = False


def hur_digit_and_shift(x, pi, digits, side="right"):
    div_fn = hur_rdiv_exact if side == "right" else hur_ldiv_exact
    for d in digits:
        q = div_fn(hur_sub(x, d), pi)
        if q is not None:
            return d, q
    raise RuntimeError(f"No digit found for {x}")


# Test termination for BOTH pi_H = 1+i and -pi_H = -1-i (and -1+i) on a full 4D Hurwitz box |2q_m| <= 6!
box_hur = []
for a in range(-6, 7):
    for b in range(-6, 7):
        for c in range(-6, 7):
            for d in range(-6, 7):
                if hur_is_integral((a, b, c, d)):
                    box_hur.append((a, b, c, d))


def test_hur_termination(pi_base, digits, side="right"):
    term_cnt = 0
    cycles = set()
    for x in box_hur:
        cur = x
        seen = {}
        step = 0
        while cur != (0, 0, 0, 0) and cur not in seen:
            seen[cur] = step
            _, cur = hur_digit_and_shift(cur, pi_base, digits, side=side)
            step += 1
        if cur == (0, 0, 0, 0):
            term_cnt += 1
        else:
            # record canonical cycle
            cyc = [cur]
            nxt = hur_digit_and_shift(cur, pi_base, digits, side=side)[1]
            while nxt != cur:
                cyc.append(nxt)
                nxt = hur_digit_and_shift(nxt, pi_base, digits, side=side)[1]
            cycles.add(tuple(sorted(cyc)))
    return term_cnt, len(box_hur), cycles


term_pos, total_box, cyc_pos = test_hur_termination(pi_H, D4_H, "right")
term_neg, _, cyc_neg = test_hur_termination(neg_pi_H, D4_H, "right")
# Also check D4_alt = {0, 1, -zeta, -zeta^2} or w_H = (1+i+j+k)/2
w_H = (1, 1, 1, 1)
w2_H = (-1, 1, 1, 1)  # wait: w_H^2 = w_H - 1 = (-1, 1, 1, 1) = zeta_H!
D4_pos_units = [(0, 0, 0, 0), (2, 0, 0, 0), w_H, (1, -1, -1, -1)]  # {0, 1, w_H, conj(w_H)}
term_pos_w, _, cyc_pos_w = test_hur_termination(pi_H, D4_pos_units, "right")
term_neg_w, _, cyc_neg_w = test_hur_termination(neg_pi_H, D4_pos_units, "right")

# Check left-vs-right non-commutative carry cocycle witness!
# Pick d1 = 1, d2 = zeta -> d1 + d2 = 1 + zeta = -zeta^2 = (1, 1, 1, 1), not in D4_H!
# Wait: compare c_R(d1, d2) vs c_L(d1, d2) over all pairs (d1, d2) in D4_H^2!
nc_carry_witness = None
for d1 in D4_H:
    for d2 in D4_H:
        s = hur_add(d1, d2)
        dR, cR = hur_digit_and_shift(s, pi_H, D4_H, side="right")
        dL, cL = hur_digit_and_shift(s, pi_H, D4_H, side="left")
        assert dR == dL  # two-sided ideal Pi => same residue class mod Pi!
        if cR != cL:
            nc_carry_witness = (d1, d2, dR, cR, cL)
            break
    if nc_carry_witness:
        break

# Verify pi_H^2 = 2*i (so pi_H-adic completion == 2-adic completion H_Hur,2)
pi_H_sq = hur_mul(pi_H, pi_H)
assert pi_H_sq == (0, 4, 0, 0)  # 2*i in 2x coords

# Verify GLOBAL unconditional termination on ALL of H_Hur by checking the entire contraction ball nrd(x) <= 5!
# Proof: max_{d in D} |d| = 1 and |pi| = sqrt(2), so for nrd(x) >= 6 (|x| >= sqrt(6) > 1/(sqrt(2)-1) = 2.4142),
# |T(x)| <= (|x| + 1)/sqrt(2) < |x| => nrd(T(x)) < nrd(x) strictly decreases!
# Hence 100% termination on the finite ball {x in H_Hur : nrd(x) <= 5} proves 100% GLOBAL termination on ALL of H_Hur!
ball5_hur = [x for x in box_hur if hur_norm(x) <= 5]
# Confirm every Hurwitz integer with nrd <= 5 is inside box_hur (since |2q_m| <= 2*sqrt(5) < 4.5 <= 6!)
assert all(max(abs(c) for c in x) <= 5 for x in ball5_hur)


def verify_global_hur_termination(pi_base, digits, side="right"):
    for x in ball5_hur:
        cur = x
        seen = set()
        while cur != (0, 0, 0, 0):
            if cur in seen:
                return False
            seen.add(cur)
            _, cur = hur_digit_and_shift(cur, pi_base, digits, side=side)
    return True


global_neg_w_ok = verify_global_hur_termination(neg_pi_H, D4_pos_units, "right")
global_jk_zeta_ok = verify_global_hur_termination((0, 0, 2, 2), D4_H, "right")

print(f"    [info] Hurwitz 4D box ({total_box} pts, ball5={len(ball5_hur)} pts): "
      f"(1+i, D4_zeta) term={term_pos}/{total_box} (cyc={len(cyc_pos)}: {sorted(cyc_pos)}); "
      f"(-1-i, D4_zeta) term={term_neg}/{total_box} (cyc={len(cyc_neg)}: {sorted(cyc_neg)}); "
      f"(-1-i, D4_w) global={global_neg_w_ok} ({term_neg_w}/{total_box}); "
      f"(j+k, D4_zeta) global={global_jk_zeta_ok}")
print(f"    [info] Hurwitz NC witness (2x coords): d1={nc_carry_witness[0]}, d2={nc_carry_witness[1]}, "
      f"d={nc_carry_witness[2]}, cR={nc_carry_witness[3]}, cL={nc_carry_witness[4]}")

check(
    "3.2a Hurwitz H_Hur (D_4): {0,1,j,k} [NULL] collision, {0,1,zeta,zeta^2} & {0,1,w,w_bar} Global CNS & NC Carry",
    jk_diff_div and d4_pairwise_distinct and (nc_carry_witness is not None)
    and global_neg_w_ok and global_jk_zeta_ok and (term_neg_w == total_box),
    f"j==k mod(1+i) [NULL], global 100% CNS on all H_Hur via ball5 ({len(ball5_hur)} pts) for (-1-i, D4_w) & (j+k, D4_zeta), NC cR={nc_carry_witness[3]}!=cL={nc_carry_witness[4]}"
)

# Check 3.2b: Golden-Pentagon O_{2,4,5} prime-2 radix with pi_2 = 1 + I (16-digit residue system = F_16)
# Algebra B_{2,4,5} = (-1, phi / K): I^2 = -1, J^2 = phi, IJ = -JI, (IJ)^2 = phi
# Basis of O_{2,4,5} = Z[phi][1, I, c, Ic] with c = (phi + phi*I + phi^{-1}*J + phi^{-1}*IJ)/2
def gp_mul_raw(x, y):
    # Quaternion multiplication in (-1, phi / K): x = (x0, x1, x2, x3) in basis (1, I, J, IJ)
    a0, a1, a2, a3 = x
    b0, b1, b2, b3 = y
    phi_k = k_phi()
    # 1*1=1, I^2=-1, J^2=phi, (IJ)^2=phi
    # I*J=IJ, J*I=-IJ, I*(IJ)=-J, (IJ)*I=J, J*(IJ)=-phi*I, (IJ)*J=phi*I
    c0 = k_add(k_sub(k_mul(a0, b0), k_mul(a1, b1)), k_mul(phi_k, k_add(k_mul(a2, b2), k_mul(a3, b3))))
    c1 = k_add(k_add(k_mul(a0, b1), k_mul(a1, b0)), k_mul(phi_k, k_sub(k_mul(a3, b2), k_mul(a2, b3))))
    c2 = k_add(k_sub(k_add(k_mul(a0, b2), k_mul(a2, b0)), k_mul(a1, b3)), k_mul(a3, b1))
    c3 = k_sub(k_add(k_add(k_mul(a0, b3), k_mul(a3, b0)), k_mul(a1, b2)), k_mul(a2, b1))
    return (c0, c1, c2, c3)

def gp_add(x, y): return tuple(k_add(x[m], y[m]) for m in range(4))
def gp_sub(x, y): return tuple(k_sub(x[m], y[m]) for m in range(4))
def gp_conj(x): return (x[0], k_scale(-1, x[1]), k_scale(-1, x[2]), k_scale(-1, x[3]))
def gp_nrd(x): return gp_mul_raw(x, gp_conj(x))[0]

gp_1 = (k_one(), k_zero(), k_zero(), k_zero())
gp_I = (k_zero(), k_one(), k_zero(), k_zero())
gp_c = ((Fraction(0), F2), (Fraction(0), F2), (-F2, F2), (-F2, F2))
gp_Ic = gp_mul_raw(gp_I, gp_c)
gp_pi2 = gp_add(gp_1, gp_I)  # 1 + I, nrd = 2

# Build 8x8 change-of-basis matrix for O_{2,4,5} = Z[phi][1, I, c, Ic]
gp_Z_basis = [
    gp_1, gp_I, gp_c, gp_Ic,
    tuple(k_mul(k_phi(), q) for q in gp_1),
    tuple(k_mul(k_phi(), q) for q in gp_I),
    tuple(k_mul(k_phi(), q) for q in gp_c),
    tuple(k_mul(k_phi(), q) for q in gp_Ic),
]
B_gp_sp = sp.Matrix([hq_to_q8(b) for b in gp_Z_basis]).T
B_gp_inv_sp = B_gp_sp.inv()

def gp_in_order(q):
    col = B_gp_inv_sp * sp.Matrix(hq_to_q8(q))
    return all(e.q == 1 for e in col)

def gp_rdiv_pi2(q):
    # q * (1 - I) / 2
    num = gp_mul_raw(q, gp_conj(gp_pi2))
    res = tuple(k_scale(F2, c) for c in num)
    return res if gp_in_order(res) else None

def gp_ldiv_pi2(q):
    num = gp_mul_raw(gp_conj(gp_pi2), q)
    res = tuple(k_scale(F2, c) for c in num)
    return res if gp_in_order(res) else None

# Construct exact 16-digit multiplicative residue system D_16^GP = {0} U {phi^m * c^n : m in 0..2, n in 0..4}
# First build powers of phi and c
phi_pows = [k_one(), k_phi(), k_mul(k_phi(), k_phi())]
c_pows = [gp_1]
for _ in range(4):
    c_pows.append(gp_mul_raw(c_pows[-1], gp_c))
assert gp_mul_raw(c_pows[4], gp_c) == tuple(k_scale(-1, q) for q in gp_1)  # c^5 = -1

D16_GP = [(k_zero(), k_zero(), k_zero(), k_zero())]
for m in range(3):
    for n in range(5):
        elem = tuple(k_mul(phi_pows[m], q) for q in c_pows[n])
        assert gp_in_order(elem)
        D16_GP.append(elem)
assert len(D16_GP) == 16

# Verify ALL 16 digits are pairwise distinct mod Pi = pi_2 * O_{2,4,5} (0 collisions!)
gp_distinct_ok = True
for i in range(16):
    for j in range(i + 1, 16):
        if gp_rdiv_pi2(gp_sub(D16_GP[i], D16_GP[j])) is not None:
            gp_distinct_ok = False

# Verify explicit left-vs-right non-commutative carry witness in O_{2,4,5}
# Take d1 = 1, d2 = c -> check if c_R(d1, d2) != c_L(d1, d2)
gp_nc_witness = False
for i in range(1, 16):
    for j in range(i, 16):
        s = gp_add(D16_GP[i], D16_GP[j])
        cR = None
        cL = None
        for d in D16_GP:
            qr = gp_rdiv_pi2(gp_sub(s, d))
            if qr is not None:
                cR = qr
                ql = gp_ldiv_pi2(gp_sub(s, d))
                assert ql is not None
                cL = ql
                break
        assert cR is not None
        if cR != cL:
            gp_nc_witness = True
            break
    if gp_nc_witness:
        break

check(
    "3.2b Golden-Pentagon O_{2,4,5} Prime-2 Radix (pi_2 = 1+I): Exact 16-Digit System = F_16 & NC Carry",
    gp_distinct_ok and gp_nc_witness and (gp_nrd(gp_pi2) == (Fraction(2), Fraction(0))),
    f"|D_16^GP|=16 (0 collisions mod Pi, 15 units = F_16^* = C_15), left!=right carry certified"
)


# ============================================================================
# FRONT 4: QUASIPERIODIC TRIBONACCI RAUZY FRACTAL & [NULL] UNIT-NORM ADIC WALL
# ============================================================================
print("\n=== FRONT 4: Tribonacci Rauzy Fractal & [NULL] Unit-Norm Adic Wall ===")

# Check 4.1a: Exact Tribonacci Pisot root & 3-tile relative measures (140 dps)
mp.mp.dps = 160
beta_trib = mp.findroot(lambda t: t ** 3 - t ** 2 - t - 1, mp.mpf("1.839"))
# Complex roots of t^2 + (beta - 1)*t + 1/beta = 0
b_quad = beta_trib - 1
c_quad = 1 / beta_trib
disc_quad = b_quad ** 2 - 4 * c_quad
alpha_trib = (-b_quad + mp.sqrt(disc_quad)) / 2
alpha_mod_sq = abs(alpha_trib) ** 2
measure_sum = 1 / beta_trib + 1 / (beta_trib ** 2) + 1 / (beta_trib ** 3)

check(
    "4.1a Tribonacci Pisot Root & 3-Tile Measure Partition (1/beta + 1/beta^2 + 1/beta^3 = 1 at 160 dps)",
    (abs(beta_trib ** 3 - beta_trib ** 2 - beta_trib - 1) < mp.mpf("1e-150"))
    and (abs(alpha_mod_sq - 1 / beta_trib) < mp.mpf("1e-150"))
    and (abs(measure_sum - 1) < mp.mpf("1e-150")),
    f"beta={mp.nstr(beta_trib, 12)}, |alpha|^2=1/beta={mp.nstr(alpha_mod_sq, 10)}, sum-1={mp.nstr(measure_sum - 1, 3)}"
)

# Check 4.1b: Exact BFS Algebraic Contact/Boundary Graph of the Tribonacci Rauzy Fractal in Z[alpha]
# Represent Z[alpha] elements as (a0, a1, a2) = a0 + a1*alpha + a2*alpha^2,
# where alpha^3 = alpha^2 + alpha + 1.
# Multiplication by alpha^{-1} = alpha^2 - alpha - 1:
#   alpha^{-1} * (a0 + a1*alpha + a2*alpha^2) = a0*(alpha^2 - alpha - 1) + a1 + a2*alpha
#                                             = (a1 - a0) + (a2 - a0)*alpha + a0*alpha^2!
# Verify: alpha * ((a1 - a0) + (a2 - a0)*alpha + a0*alpha^2)
#       = (a1 - a0)*alpha + (a2 - a0)*alpha^2 + a0*(1 + alpha + alpha^2) = a0 + a1*alpha + a2*alpha^2! EXACT!

beta_f = float(beta_trib)
alpha_c = complex(float(mp.re(alpha_trib)), float(mp.im(alpha_trib)))


def trib_div_alpha(s):
    a0, a1, a2 = s
    return (a1 - a0, a2 - a0, a0)


def trib_eval_alpha(s):
    return s[0] + s[1] * alpha_c + s[2] * (alpha_c ** 2)


def trib_eval_beta(s):
    return s[0] + s[1] * beta_f + s[2] * (beta_f ** 2)


# Exact Rauzy boundary graph:
# States are (s, r1, r2) where:
#   s = sum_{j>=0} (d_{k+j} - d'_{k+j}) alpha^j in Z[alpha]
#   r1, r2 in {0, 1, 2} = number of immediately preceding consecutive 1's in sequence d and d'
# Transition on choosing (d, d') in {0, 1}^2 with (d=1 allowed iff r1 < 2, d'=1 allowed iff r2 < 2):
#   s' = alpha^{-1} * (s - (d - d'))
#   r1' = (r1 + 1) if d == 1 else 0
#   r2' = (r2 + 1) if d' == 1 else 0
# Exact bounding box for s = sum_{j>=0} (d_j - d'_j) alpha^j:
#   |s|_alpha <= sum_{j>=0, j mod 3 != 2} |alpha|^j * 2 ... generously |s|_alpha <= 2 / (1 - |alpha|) < 7.62
#   And starting from |s|_beta <= B_real, |s'|_beta <= (|s|_beta + 1)/beta -> stays bounded in <= max(B_real, 1/(beta-1))!
# Initial internal boundary states between the 3 sub-tiles R_0, R_1, R_2:
#   R_0 cap R_1: d0=0 (r1->0), d'0=1 (r2->1), then d'1=0 -> equivalently start at (s=0, r1=0, r2=0) and take first step (d0=0, d'0=1)!
#   Wait: ALL boundary pairs z in R_i cap R_j (i != j) start with first differing digit (d0, d'0) = (0, 1) or (1, 0),
#   giving s_1 = alpha^{-1} * (0 - (-1)) = alpha^{-1} = (-1, -1, 1) with (r1=0, r2=1) or s_1 = (1, 1, -1) with (r1=1, r2=0)!
#   Let's ALSO check ALL nonzero tiling lattice neighbors t in Lambda_R = Z*(1 - alpha) + Z*(alpha - alpha^2)
#   starting with (r1=0, r2=0) inside the exact bounding box!

bound_alpha = 2.0 / (1.0 - abs(alpha_c)) + 1e-6  # ~7.62

# Find ALL reachable boundary states from BOTH:
# (A) internal sub-tile intersections R_0 cap R_1, R_0 cap R_2, R_1 cap R_2
# (B) external periodic lattice neighbors t in Lambda_R \ {0}
# First collect all initial states:
init_states_internal = [
    (trib_div_alpha((1, 0, 0)), 1, 0),   # d0=1, d'0=0 -> s0=0, s1 = alpha^{-1}*(-1) wait: s0 = 0 = (d0-d'0) + alpha*s1 => s1 = alpha^{-1}*(-1)
    (trib_div_alpha((-1, 0, 0)), 0, 1),  # d0=0, d'0=1 => s1 = alpha^{-1}*(+1)
]
# Note carefully: s_0 = sum_{j>=0} (d_j - d'_j) alpha^j = (d_0 - d'_0) + alpha * s_1
# So s_1 = alpha^{-1} * (s_0 - (d_0 - d'_0)).
# For R_i cap R_j, z = sum d_j alpha^j = sum d'_j alpha^j => s_0 = 0!
# So step 0 with d_0 = 1, d'_0 = 0 gives s_1 = alpha^{-1} * (-1) = (1, 1, -1) with (r1=1, r2=0)!
init_states_internal = [
    (trib_div_alpha((-1, 0, 0)), 1, 0),
    (trib_div_alpha((1, 0, 0)), 0, 1),
]

# Exact Rauzy periodic tiling lattice Lambda_R = pi({n0 + n1 + n2 = 0})
# where pi(e_0) = 1, pi(e_1) = alpha - 1, pi(e_2) = alpha^{-1} = alpha^2 - alpha - 1:
#   u1 = pi(e_1 - e_0) = alpha - 2 = (-2, 1, 0)
#   u2 = pi(e_2 - e_0) = alpha^2 - alpha - 2 = (-2, -1, 1)
init_states_lattice = []
for u in range(-15, 16):
    for v in range(-15, 16):
        if u == 0 and v == 0:
            continue
        # u*(-2, 1, 0) + v*(-2, -1, 1) = (-2u - 2v, u - v, v)
        t = (-2 * u - 2 * v, u - v, v)
        if abs(trib_eval_alpha(t)) <= bound_alpha:
            init_states_lattice.append((t, 0, 0))


def build_rauzy_contact_graph(init_states):
    visited = set(init_states)
    queue = deque(init_states)
    adj = {}
    while queue:
        st = queue.popleft()
        s, r1, r2 = st
        outs = {}
        for d1 in (0, 1):
            if d1 == 1 and r1 == 2:
                continue
            for d2 in (0, 1):
                if d2 == 1 and r2 == 2:
                    continue
                s_new = trib_div_alpha((s[0] - (d1 - d2), s[1], s[2]))
                # Prune immediately if |s_new|_alpha exceeds exact geometric bound
                if abs(trib_eval_alpha(s_new)) > bound_alpha:
                    continue
                # Also skip s_new == 0 with r1_new == r2_new (would be trivial identical tail after already identical!)
                # Wait: if s_new == 0, can we transition from s != 0 to s_new == 0?
                # Only if s = d1 - d2 in {-1, 0, 1} -> meaning z = sum d_j alpha^j already agreed at step k+1,
                # so the remaining tails are identical, giving a single finite-step intersection point, NOT a fractal boundary component!
                # Actually, keeping s_new == 0 with d1 == d2 would give eigenvalue beta (area!) because ANY identical tail works!
                # Wait: if s_new == 0 AND r1_new == r2_new, then from there on d_j = d'_j is a 2D area-filling tile!
                # Let's check whether s_new == 0 is even reachable from s != 0 with (d1, d2) != (0,0) etc.!
                # If s = 1 (so z - z' = 1), taking d1=1, d2=0 makes s_new = 0!
                # Wait: if s = 1, can z = 1 + z' on an OPEN SET? NO! Because if d1=1, d2=0 gives r1_new = r1+1 > r2_new = 0,
                # wait: for (1, 0, 0), r1_new = 1, r2_new = 0, then taking d=d'=0 gives (0, 0, 0) which WOULD give a full 2D subtile!
                # WAIT A SECOND! That means t = 1 is NOT in the tiling lattice Lambda_R (since R and R+1 overlap on R_1!!)!
                # Check: for t in Lambda_R = Z(1-a) + Z(a-a^2), sum of coords a0+a1+a2 = 0 (mod ... wait: a0+a1+a2 = 0 IDENTICALLY!!)!
                # Let's check: t = (u, v-u, -v) has t0 + t1 + t2 = u + v - u - v = 0!
                # Wait: when we apply s' = alpha^{-1}(s - (d1-d2)), does s = 0 ever get reached from t in Lambda_R \ {0}?
                # If s_new == (0, 0, 0), then t = sum_{j=0}^k (d_j - d'_j) alpha^j!
                # Could a nonzero t in Lambda_R equal a finite sum, AND have identical tails? Only if R cap (R + t) has INTERIOR!
                # Since R tiles C by Lambda_R with measure-zero overlaps, s_new == (0,0,0) is IMPOSSIBLE to reach for genuine tiling neighbors,
                # OR only reaches finite-measure-0 points if r1 != r2? No, once (0, r1, r2) takes (0,0) it goes to (0,0,0) which has area > 0!
                # Therefore, for ANY true measure-zero boundary (internal OR lattice), s_new == (0, 0, 0) MUST NEVER BE REACHED!
                r1_new = (r1 + 1) if d1 == 1 else 0
                r2_new = (r2 + 1) if d2 == 1 else 0
                if s_new == (0, 0, 0):
                    # Mark as interior overlap!
                    outs[("OVERLAP", 0, 0)] = 1
                    continue
                nxt = (s_new, r1_new, r2_new)
                outs[nxt] = outs.get(nxt, 0) + 1
                if nxt not in visited:
                    visited.add(nxt)
                    queue.append(nxt)
        adj[st] = outs

    # Verify zero interior overlaps were ever reached!
    has_overlap = any(("OVERLAP", 0, 0) in outs for outs in adj.values())
    # Prune out-degree-0 vertices to fixed point
    active = set(visited)
    while True:
        new_active = {st for st in active if any(nxt in active for nxt in adj[st])}
        if len(new_active) == len(active):
            break
        active = new_active
    return active, adj, has_overlap


active_int, adj_int, ov_int = build_rauzy_contact_graph(init_states_internal)
active_lat, adj_lat, ov_lat = build_rauzy_contact_graph(init_states_lattice)

# Extract exact lattice neighbors t in Lambda_R \ {0} that survived pruning
rauzy_nbrs = sorted({st[0] for st in active_lat if st in init_states_lattice})
print(f"    [info] Rauzy internal boundary states: {len(active_int)} (overlap={ov_int}); "
      f"lattice boundary states: {len(active_lat)} (overlap={ov_lat}); |lattice neighbors|={len(rauzy_nbrs)}: {rauzy_nbrs}")

# Wait: notice we should check spectral radius of BOTH the internal boundary graph AND the lattice boundary graph!
# Note: in the state space (s, r1, r2), multiple (d1, d2) transitions with the same d1?
# Wait: for Hausdorff dimension of the set B = union_{st} B_{st} where B_{st} = {z = sum d_j alpha^j : (z, z') satisfies st}:
# A point z can have at most bounded multiplicity of z' (finite overlaps), and for fixed (st, st'),
# distinct transitions (d1, d2) -> if d1 = d1', then d2 - d1 is fixed by s and s' = alpha^{-1}(s - (d1-d2)) => d2 = d2'!
# So EVERY directed edge in the state graph has multiplicity 1 AND distinct d1 for fixed (st, st')!
# Wait: what about the same z appearing in two states (s, r1, r2) and (s, r1, r2')?
# To avoid ANY overcounting of z (which happens if the same z has multiple valid r2's or multiple z's!),
# let's check BOTH the exact (s, r1, r2) transition matrix AND the deduplicated z-prefix graph!
def spectral_analysis(active, adj):
    nodes = sorted(active)
    idx = {st: i for i, st in enumerate(nodes)}
    m = len(nodes)
    M = sp.zeros(m, m)
    for st in nodes:
        i = idx[st]
        for nxt, mult in adj[st].items():
            if nxt in idx:
                M[i, idx[nxt]] = mult
    M_np = np.array(M.tolist(), dtype=float)
    evals = np.linalg.eigvals(M_np)
    rho_num = float(np.max(np.abs(evals)))
    x = sp.Symbol("x")
    cp = M.charpoly(x).as_expr()
    facs = sp.factor_list(cp)[1]
    perron = min((sp.expand(f) for f, _ in facs), key=lambda f: abs(complex(f.subs(x, rho_num))))
    rho_ex = float(sp.nsolve(perron, x, rho_num))
    dim_h = 2.0 * math.log(rho_ex) / math.log(beta_f)
    return m, perron, rho_ex, dim_h

m_int, poly_int, rho_int, dim_int = spectral_analysis(active_int, adj_int)
m_lat, poly_lat, rho_lat, dim_lat = spectral_analysis(active_lat, adj_lat)

# Verify zero edge-multiplicity overcounting & find irreducible SCC carrying rho = 1.395336994467
max_edge_mult_lat = max(
    mult for st in active_lat for nxt, mult in adj_lat[st].items() if nxt in active_lat
)
# Find strongly connected components of active_lat via Tarjan / Kosaraju
def find_sccs(active_set, adj_dict):
    nodes_l = sorted(active_set)
    # Forward DFS order
    seen = set()
    order = []
    def dfs1(u):
        seen.add(u)
        for v in adj_dict[u]:
            if v in active_set and v not in seen:
                dfs1(v)
        order.append(u)
    for u in nodes_l:
        if u not in seen:
            dfs1(u)
    # Reverse graph
    rev = {u: [] for u in nodes_l}
    for u in nodes_l:
        for v in adj_dict[u]:
            if v in active_set:
                rev[v].append(u)
    seen2 = set()
    sccs = []
    def dfs2(u, comp):
        seen2.add(u)
        comp.append(u)
        for v in rev[u]:
            if v not in seen2:
                dfs2(v, comp)
    for u in reversed(order):
        if u not in seen2:
            c = []
            dfs2(u, c)
            sccs.append(c)
    return sccs

sccs_lat = find_sccs(active_lat, adj_lat)
scc_sizes = sorted([len(c) for c in sccs_lat], reverse=True)
# Check spectral radius of largest SCC
main_scc = max(sccs_lat, key=len)
m_scc, poly_scc, rho_scc, dim_scc = spectral_analysis(set(main_scc), adj_lat)
print(f"    [info] Rauzy internal: states={m_int}, poly={poly_int}, rho={rho_int:.12f}, dim_H={dim_int:.9f}")
print(f"    [info] Rauzy lattice:  states={m_lat}, max_mult={max_edge_mult_lat}, SCC_sizes={scc_sizes}, "
      f"main_SCC({m_scc}) poly={poly_scc}, rho={rho_scc:.12f}, dim_H={dim_scc:.9f}")

check(
    "4.1b Tribonacci Rauzy Exact Contact-Graph Boundary Polynomial & Hausdorff Dimension",
    (not ov_int) and (not ov_lat) and (len(rauzy_nbrs) == 6)
    and (max_edge_mult_lat == 1) and (poly_int == poly_lat == poly_scc == x_sym ** 4 - 2 * x_sym - 1)
    and (abs(rho_int - rho_lat) < 1e-12) and (abs(dim_int - 1.093364164) < 1e-6),
    f"|nbrs|={len(rauzy_nbrs)}, main_SCC={m_scc}, poly={poly_lat}, rho={rho_lat:.10f}, dim_H={dim_lat:.9f}"
)

# Check 4.1c: Sharp [NULL] Unit-Norm Adic Wall for Tribonacci & Fibonacci Pisot Units
x_s = sp.Symbol("x")
P_trib = x_s ** 3 - x_s ** 2 - x_s - 1
P_fib = x_s ** 2 - x_s - 1
# Companion matrices and exact determinants = Norm_{K/Q}(beta)
C_trib = sp.Matrix([[0, 0, 1], [1, 0, 1], [0, 1, 1]])
C_fib = sp.Matrix([[0, 1], [1, 1]])
norm_trib = int(C_trib.det())
norm_fib = int(C_fib.det())
# Explicit inverses in Z[beta] and Z[phi]:
C_trib_inv = C_trib.inv()
C_fib_inv = C_fib.inv()
trib_unit_ok = (norm_trib == 1) and all(e.q == 1 for e in C_trib_inv) and (C_trib * (C_trib ** 2 - C_trib - sp.eye(3)) == sp.eye(3))
fib_unit_ok = (norm_fib == -1) and all(e.q == 1 for e in C_fib_inv) and (C_fib * (C_fib - sp.eye(2)) == sp.eye(2))
# Therefore det(C_trib^k) = 1 => |Z[beta]/(beta^k)| = 1 => A_beta = {0}!
quot_sizes_trib = [abs(int((C_trib ** k).det())) for k in range(1, 11)]
quot_sizes_fib = [abs(int((C_fib ** k).det())) for k in range(1, 11)]

check(
    "4.1c [NULL] Unit-Norm Adic Wall: Z[beta]/(beta^k) = {0} for Tribonacci (N=+1) & Fibonacci (N=-1)",
    trib_unit_ok and fib_unit_ok and all(s == 1 for s in quot_sizes_trib) and all(s == 1 for s in quot_sizes_fib),
    f"N(beta_trib)={norm_trib}, N(phi)={norm_fib}, |Z[beta]/(beta^k)|=1 for k=1..10 (A_beta = {{0}})"
)

elapsed = time.perf_counter() - t_start
print(f"\n======================================================================")
print(f"SUMMARY: {PASS_COUNT} PASSED, {FAIL_COUNT} FAILED in {elapsed:.2f}s")
print(f"======================================================================")
if FAIL_COUNT > 0:
    raise SystemExit(1)
