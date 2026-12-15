"""
Batched high-precision verification script for:
  theorems/sqr_geometry_integration.md

Checks Parts I-V:
  I.   Rank integration A_bar_s, M_bar_s; inverse-rank reduction at s=1; exact closed forms at
       s=-1 (BC, deg, can) and s=-2 (0-gauge); s-monotonicity; QuantumRank.lean s-generalization.
  II.  Stolarsky mean integral of Phi'_{s,q}(x), s <-> -1-s reflection duality, Stieltjes/Thorin
       averaged measures (s=0, s=-1/2), closed-form Phi_bar_s(x), Green/Stokes flux.
  III. Psi-potential theorem for int M_{s,q}(a,b) db and V_M(s,q); closed forms at s=-1;
       Rank-0 lse_h double integral; endpoint slopes of V_A(1,q), V_M(1,q); 3D/4D volumes;
       deformed Sophomore's Dream I(s,q) (incomplete-gamma series at s=-1, rational Beta sequence
       at s=0, endpoint slopes at s=1).
  IV.  Complex contour/period integrals at s=1, s=0, s=-1 (deg residue 8S-5P-12);
       elliptic Legendre-circle exterior Cauchy moments on rhombic lattice T=0.5.
  V.   Double Phi-weighted integrals via Omega_{s,q} for Strip 1 and Strip 2.

Designed to run in < 25 seconds with <= 4 CPU threads.
"""

import os
import time
import mpmath as mp

# Enforce thread cap defensively inside Python as well
for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(var, "4")

t0_total = time.perf_counter()
mp.mp.dps = 30

# ============================================================================
# Core (s, q) generator and operation helpers
# ============================================================================

def Phi_prime(s, q, u):
    s = mp.mpf(s); q = mp.mpf(q); u = mp.mpf(u)
    if s == 0:
        return u**(-q)
    return ((1 - q) + q * u**(-s))**(1 / s)

def Phi_can(s, q, u):
    """Canonical + -> * gauge: Phi_{s,q}^{can}(1) = 1 - q."""
    s = mp.mpf(s); q = mp.mpf(q); u = mp.mpf(u)
    if q == 0:
        return u
    if q == 1:
        return mp.log(u)
    if s == 1:
        return (1 - q) * u + q * mp.log(u)
    if s == 0:
        return (1 - q) + (u**(1 - q) - 1) / (1 - q)
    if s == -1:
        return (1 - q) + mp.log((1 - q) + q * u) / q
    if s == mp.mpf('0.5'):
        return (1 - q) + (1 - q)**2 * (u - 1) + 4 * q * (1 - q) * (mp.sqrt(u) - 1) + q**2 * mp.log(u)
    if s == mp.mpf('-0.5'):
        if abs(q) < mp.mpf('1e-4'):
            return (1 - q) + mp.quad(lambda t: Phi_prime(s, q, t), [1, u], maxdegree=6)
        w = (1 - q) + q * mp.sqrt(u)
        return (1 - q) + 2 / q**2 * (mp.log(w) + (1 - q) / w - (1 - q))
    if s == 2:
        r = mp.sqrt((1 - q) * u**2 + q)
        sq = mp.sqrt(q)
        return (1 - q) + r - 1 - sq * mp.log((sq + r) / (u * (sq + 1)))
    if s == -2:
        if abs(q) < mp.mpf('1e-4') or abs(1 - q) < mp.mpf('1e-4'):
            return (1 - q) + mp.quad(lambda t: Phi_prime(s, q, t), [1, u], maxdegree=6)
        c = mp.sqrt(q / (1 - q))
        return (1 - q) + (mp.asinh(c * u) - mp.asinh(c)) / mp.sqrt(q)
    # General s via quadrature
    return (1 - q) + mp.quad(lambda t: Phi_prime(s, q, t), [1, u], maxdegree=6)

def Phi_BC(s, q, u):
    """Box-Cox gauge: Phi_{s,q}^{BC}(1) = 0."""
    return Phi_can(s, q, u) - (1 - mp.mpf(q))

def Phi_inv_can(s, q, target, u_guess=None):
    """Exact or Newton inversion of Phi_can(s, q, u) = target."""
    s = mp.mpf(s); q = mp.mpf(q); target = mp.mpf(target)
    if q == 0:
        return target
    if q == 1:
        return mp.exp(target)
    if s == 1:
        al = (1 - q) / q
        return mp.lambertw(al * mp.exp(target / q)) / al
    if s == 0:
        z = 1 - q
        return (1 + z * (target - z))**(1 / z)
    if s == -1:
        return (mp.exp(q * (target - (1 - q))) - (1 - q)) / q
    if s == -2:
        c = mp.sqrt(q / (1 - q))
        return mp.sinh(mp.sqrt(q) * (target - (1 - q)) + mp.asinh(c)) / c
    # Newton iteration for other s
    u = mp.mpf(u_guess) if u_guess is not None else mp.mpf('1.0')
    if u <= 0:
        u = mp.mpf('0.5')
    for _ in range(40):
        f = Phi_can(s, q, u) - target
        if abs(f) < mp.mpf('1e-28'):
            return u
        fp = Phi_prime(s, q, u)
        step = f / fp
        u_new = u - step
        if u_new <= 0:
            u_new = u / 2
        u = u_new
    return u

def A_can(s, q, a, b):
    if q == 0:
        return mp.mpf(a) + mp.mpf(b)
    if q == 1:
        return mp.mpf(a) * mp.mpf(b)
    if s == 1:
        al = (1 - mp.mpf(q)) / mp.mpf(q)
        return mp.lambertw(al * a * b * mp.exp(al * (a + b))) / al
    if s == -1:
        q = mp.mpf(q)
        return (((1 - q) + q * a) * ((1 - q) + q * b) * mp.exp(q * (1 - q)) - (1 - q)) / q
    if s == 0:
        z = 1 - mp.mpf(q)
        return (a**z + b**z - 1 + z**2)**(1 / z)
    tgt = Phi_can(s, q, a) + Phi_can(s, q, b)
    return Phi_inv_can(s, q, tgt, u_guess=(1 - q) * (a + b) + q * (a * b))

def M_can(s, q, a, b):
    if q == 0:
        return mp.mpf(a) * mp.mpf(b)
    if q == 1:
        return mp.mpf(a)**mp.mpf(b)
    if s == 1:
        al = (1 - mp.mpf(q)) / mp.mpf(q)
        return mp.lambertw(al * (a**b) * mp.exp(al * a * b)) / al
    if s == -1:
        q = mp.mpf(q)
        return (mp.exp((b - 1) * q * (1 - q)) * ((1 - q) + q * a)**b - (1 - q)) / q
    if s == 0:
        z = 1 - mp.mpf(q)
        return (b * a**z + (b - 1) * (z**2 - 1))**(1 / z)
    tgt = b * Phi_can(s, q, a)
    return Phi_inv_can(s, q, tgt, u_guess=max(mp.mpf('0.1'), (1 - q) * (a * b) + q * (a**b)))

def A_BC(s, q, a, b):
    if q == 0:
        return mp.mpf(a) + mp.mpf(b) - 1
    if q == 1:
        return mp.mpf(a) * mp.mpf(b)
    if s == -1:
        q = mp.mpf(q)
        return (1 - q) * (a + b - 1) + q * a * b
    if s == 0:
        z = 1 - mp.mpf(q)
        return (a**z + b**z - 1)**(1 / z)
    tgt = Phi_BC(s, q, a) + Phi_BC(s, q, b) + (1 - mp.mpf(q))
    return Phi_inv_can(s, q, tgt, u_guess=max(mp.mpf('0.1'), a * b))

def M_BC(s, q, a, b):
    if q == 0:
        return 1 + mp.mpf(b) * (mp.mpf(a) - 1)
    if q == 1:
        return mp.mpf(a)**mp.mpf(b)
    if s == -1:
        q = mp.mpf(q)
        return (((1 - q) + q * a)**b - (1 - q)) / q
    if s == 0:
        z = 1 - mp.mpf(q)
        return (b * a**z - b + 1)**(1 / z)
    tgt = b * Phi_BC(s, q, a) + (1 - mp.mpf(q))
    return Phi_inv_can(s, q, tgt, u_guess=max(mp.mpf('0.1'), a**b))

def e_can(s, q):
    """Moving identity Phi_can(s, q, e) = 0."""
    return Phi_inv_can(s, q, 0, u_guess=mp.mpf('0.5'))


# ============================================================================
# PART I: Rank Integration A_bar_s, M_bar_s, Closed Forms, Monotonicity, QuantumRank
# ============================================================================
print("=" * 72)
print("PART I: RANK INTEGRATION & QUANTUM-RANK GENERALIZATION")
print("=" * 72)

def F_mean(u, v):
    """Universal s=1 rank-averaged mean F(u,v) = v - int_u^v (y-u)/((y-u)-ln(y/v)) dy."""
    u = mp.mpf(u); v = mp.mpf(v)
    if u == v:
        return u
    val = mp.quad(lambda y: (y - u) / ((y - u) - mp.log(y / v)), [u, v], maxdegree=7)
    return v - val

# I.1 Inverse-rank reduction at s = 1
pairs_A = [(2, 3), (1, 1), (mp.mpf('0.5'), mp.mpf('0.5')), (3, mp.mpf('1.5'))]
max_err_I1 = mp.mpf('0')
for a, b in pairs_A:
    direct = mp.quad(lambda q: A_can(1, q, a, b), [0, 1], maxdegree=7)
    ibp = F_mean(a + b, a * b)
    err = abs(direct - ibp)
    max_err_I1 = max(max_err_I1, err)
    print(f"  A_bar_1({float(a):.2g},{float(b):.2g}) = {mp.nstr(ibp, 22)}  |direct - IBP| = {mp.nstr(err, 4)}")

pairs_M = [(2, 3), (3, 2), (mp.mpf('0.5'), 2), (mp.mpf('0.5'), mp.mpf('0.5')), (2, 2)]
for a, b in pairs_M:
    direct = mp.quad(lambda q: M_can(1, q, a, b), [0, 1], maxdegree=7)
    ibp = F_mean(a * b, a**b)
    err = abs(direct - ibp)
    max_err_I1 = max(max_err_I1, err)
    print(f"  M_bar_1({float(a):.2g},{float(b):.2g}) = {mp.nstr(ibp, 22)}  |direct - IBP| = {mp.nstr(err, 4)}")
assert max_err_I1 < mp.mpf('1e-24'), f"I.1 failed: {max_err_I1}"

# Small-gap slope of F(u,v)
for u in [mp.mpf('0.3'), mp.mpf('1.0'), mp.mpf('5.0')]:
    eps = mp.mpf('1e-10')
    slope_num = (F_mean(u, u + eps) - u) / eps
    slope_ex = mp.mpf('0.5') if u == 1 else (u * mp.log(u) - (u - 1)) / (u - 1)**2
    print(f"  Small-gap slope F at u={float(u)}: err = {mp.nstr(abs(slope_num - slope_ex), 4)}")

# I.2 Exact closed forms at s = -1 (BC, deg, can) and s = -2 (0-gauge)
E0 = mp.exp(mp.mpf('0.25')) * mp.sqrt(mp.pi) * mp.erf(mp.mpf('0.5'))
J_val = mp.nsum(lambda n: mp.factorial(n - 1) / mp.factorial(2 * n), [1, mp.inf])
J_hyp = mp.mpf('0.5') * mp.hyper([1, 1], [mp.mpf('1.5'), 2], mp.mpf('0.25'))
J_int = mp.quad(lambda q: (mp.exp(q * (1 - q)) - 1) / q, [0, 1], maxdegree=7)
print(f"  E0 = {mp.nstr(E0, 26)}")
print(f"  J  = {mp.nstr(J_val, 26)}  |J-hyp|={mp.nstr(abs(J_val-J_hyp),3)}  |J-int|={mp.nstr(abs(J_val-J_int),3)}")
assert abs(J_val - J_hyp) < mp.mpf('1e-28') and abs(J_val - J_int) < mp.mpf('1e-27')

for a, b in [(2, 3), (2, 2), (3, mp.mpf('1.5')), (mp.mpf('0.5'), mp.mpf('0.7'))]:
    S = a + b; P = a * b
    # s=-1 can
    dir_can = mp.quad(lambda q: A_can(-1, q, a, b), [0, 1], maxdegree=7)
    ex_can = 1 + J_val + (S + P - 3) / 2 * E0
    # s=-1 deg
    dir_deg = mp.quad(lambda q: (S + (P + 2 * S - 4) * q + (3 * P - 3 * S + 4) * q**2) / (1 + q)**2, [0, 1], maxdegree=7)
    ex_deg = 4 + (8 * mp.log(2) - 5) * (S - 4) + (4 - 5 * mp.log(2)) * (P - 4)
    # s=-1 BC
    dir_bc = mp.quad(lambda q: A_BC(-1, q, a, b), [0, 1], maxdegree=6)
    ex_bc = (S - 1 + P) / 2
    assert abs(dir_can - ex_can) < mp.mpf('1e-26')
    assert abs(dir_deg - ex_deg) < mp.mpf('1e-26')
    assert abs(dir_bc - ex_bc) < mp.mpf('1e-26')
    print(f"  s=-1 ({float(a):.2g},{float(b):.2g}): err_can={mp.nstr(abs(dir_can-ex_can),3)}, err_deg={mp.nstr(abs(dir_deg-ex_deg),3)}, err_BC={mp.nstr(abs(dir_bc-ex_bc),3)}")

# s=-1 BC Strip 2
for a, b in [(mp.mpf('2.5'), 3), (mp.mpf('0.4'), 4), (mp.mpf('2.5'), mp.mpf('0.5'))]:
    dir_m = mp.quad(lambda q: M_BC(-1, q, a, b), [0, 1], maxdegree=7)
    if b == int(b):
        n = int(b)
        ex_m = 1 + mp.fsum([(a**j - 1) / j for j in range(1, n + 1)])
    else:
        ex_m = 1 + 2 * (mp.sqrt(a) - 1 - mp.log((mp.sqrt(a) + 1) / 2))
    assert abs(dir_m - ex_m) < mp.mpf('1e-26')
    print(f"  M_bar_-1^BC({float(a)},{float(b)}): val={mp.nstr(ex_m, 18)}  err={mp.nstr(abs(dir_m-ex_m), 3)}")

# s=-2 boundary-zero gauge: A_{-2,q}^{(0)}(a,b) = a*sqrt(1 + q/(1-q)*b^2) + b*sqrt(1 + q/(1-q)*a^2)
def I_m2(c):
    c = mp.mpf(c)
    if c == 1:
        return mp.mpf(2)
    if c > 1:
        return 1 + c**2 / mp.sqrt(c**2 - 1) * mp.acos(1 / c)
    return 1 + c**2 / mp.sqrt(1 - c**2) * mp.acosh(1 / c)

for a, b in [(2, 3), (mp.mpf('0.5'), mp.mpf('0.8')), (1, 2)]:
    # Substitute u = 1-q = t^2 (du = 2t dt) to remove integrable 1/sqrt(1-q) singularity
    dir_m2 = mp.quad(lambda t: 2 * (a * mp.sqrt(b**2 - (b**2 - 1) * t**2) + b * mp.sqrt(a**2 - (a**2 - 1) * t**2)), [0, 1], maxdegree=7)
    ex_m2 = a * I_m2(b) + b * I_m2(a)
    assert abs(dir_m2 - ex_m2) < mp.mpf('1e-26')
    print(f"  A_bar_-2^(0)({float(a)},{float(b)}) = {mp.nstr(ex_m2, 20)}  err={mp.nstr(abs(dir_m2-ex_m2), 3)}")

# I.3 Monotonicity table in s for A_bar_s^can(2,3) and M_bar_s^can(2,3)
print("  Monotonicity table at (2,3) in canonical gauge:")
for s in [-2, -1, mp.mpf('-0.5'), 0, mp.mpf('0.5'), 1, 2]:
    ab = mp.quad(lambda q: A_can(s, q, 2, 3), [0, 1], maxdegree=6)
    mb = mp.quad(lambda q: M_can(s, q, 2, 3), [0, 1], maxdegree=6)
    print(f"    s={float(s):5.1f}: A_bar_s^can(2,3) = {mp.nstr(ab, 16)},  M_bar_s^can(2,3) = {mp.nstr(mb, 16)}")

# I.4 QuantumRank.lean generalization across s
def Ein(z):
    return mp.nsum(lambda n: (-1)**(n - 1) * z**n / (n * mp.factorial(n)), [1, mp.inf])

print("  QuantumRank.lean s-invariant & unpowered K_s(x) checks at x=0.3 and x=2.7:")
for x in [mp.mpf('0.3'), mp.mpf('2.7')]:
    for s in [-2, -1, mp.mpf('-0.5'), mp.mpf('0.5'), 1, 2]:
        inv_int = mp.quad(lambda q: (1 - Phi_prime(s, q, x)**(-s)) / (s * q), [0, 1], maxdegree=6)
        assert abs(inv_int - (-mp.log(x))) < mp.mpf('1e-24')
    # Unpowered K_s(x)
    K_checks = {
        -2: 2 * (1 - x + mp.log((1 + x) / 2)),
        -1: 1 - x,
        mp.mpf('-0.5'): mp.mpf('1.5') - mp.sqrt(x) - x / 2,
        0: Ein(-mp.log(x)),
        mp.mpf('0.5'): -mp.log(x) / 2 + (1 - mp.sqrt(x)),
        1: -mp.log(x),
        2: 2 * mp.log((1 + x) / (2 * x)),
    }
    max_k_err = mp.mpf('0')
    for s, exact_k in K_checks.items():
        num_k = mp.quad(lambda q: (1 - 1 / Phi_prime(s, q, x)) / q, [0, 1], maxdegree=6)
        max_k_err = max(max_k_err, abs(num_k - exact_k))
    assert max_k_err < mp.mpf('1e-24')
    print(f"    x={float(x)}: s-invariant & all 7 K_s(x) closed forms max err = {mp.nstr(max_k_err, 4)}")


# ============================================================================
# PART II: Stolarsky Means, Reflection Duality, Stieltjes Mixture, Flux
# ============================================================================
print("\n" + "=" * 72)
print("PART II: STOLARSKY MEANS, REFLECTION DUALITY & STIELTJES MIXTURES")
print("=" * 72)

def Phi_bar_prime(s, x):
    s = mp.mpf(s); x = mp.mpf(x)
    if x == 1:
        return mp.mpf('1')
    if s == 0:
        return (1 - 1 / x) / mp.log(x)
    if s == -1:
        return mp.log(x) / (x - 1)
    return (s / (s + 1)) * (x**(s + 1) - 1) / (x * (x**s - 1))

max_err_II = mp.mpf('0')
for x in [mp.mpf('0.4'), mp.mpf('2.5')]:
    for s in [-2, -1, mp.mpf('-0.5'), 0, mp.mpf('0.5'), 1, mp.mpf('1.5'), 2]:
        num = mp.quad(lambda q: Phi_prime(s, q, x), [0, 1], maxdegree=7)
        ex = Phi_bar_prime(s, x)
        max_err_II = max(max_err_II, abs(num - ex))
        # Reflection duality s <-> -1-s
        dual_err = abs(Phi_bar_prime(s, x) * Phi_bar_prime(-1 - s, x) - 1 / x)
        max_err_II = max(max_err_II, dual_err)
    # Log-average over [-1, 0]
    log_int = mp.quad(lambda s: mp.log(Phi_bar_prime(s, x)), [-1, 0], maxdegree=7)
    max_err_II = max(max_err_II, abs(log_int - (-mp.log(x) / 2)))
assert max_err_II < mp.mpf('1e-25')
print(f"  Stolarsky mean, s<->-1-s duality & log-integral max err = {mp.nstr(max_err_II, 4)}")

# Stieltjes/Thorin rank-averaged mixing measures at s=0 and s=-1/2
for x in [mp.mpf('0.4'), mp.mpf('2.5')]:
    # s = 0: Cauchy on log-odds t = ln(b/(1-b))
    st_0 = mp.quad(lambda t: ((1 + mp.exp(t)) / (1 + x * mp.exp(t))) / (mp.pi**2 + t**2), [-mp.inf, mp.inf], maxdegree=7)
    err_st0 = abs(st_0 - Phi_bar_prime(0, x))
    # s = -1/2: arcsine Beta(1/2,1/2), substitute b = sin^2(theta)
    st_mhalf = mp.quad(lambda th: (2 / mp.pi) / (mp.cos(th)**2 + x * mp.sin(th)**2), [0, mp.pi / 2], maxdegree=7)
    err_stmh = abs(st_mhalf - 1 / mp.sqrt(x))
    assert err_st0 < mp.mpf('1e-22') and err_stmh < mp.mpf('1e-26')
    print(f"  Stieltjes mix x={float(x)}: s=0 err={mp.nstr(err_st0,3)}, s=-1/2 (arcsine) err={mp.nstr(err_stmh,3)}")

# Closed-form Phi_bar_s^can(x)
for x in [mp.mpf('0.4'), mp.mpf('2.5')]:
    phi_bar_ex = {
        2: mp.mpf(2) / 3 * x - mp.mpf(1) / 6 + mp.mpf(2) / 3 * mp.log(2 * x / (x + 1)),
        1: (x + mp.log(x)) / 2,
        0: mp.mpf('0.5') - Ein(-mp.log(x)),
        mp.mpf('-0.5'): 2 * mp.sqrt(x) - mp.mpf('1.5'),
        -1: mp.mpf('0.5') - mp.polylog(2, 1 - x),
        -2: mp.mpf('0.5') + 2 * mp.log((1 + x) / 2),
    }
    max_pb_err = mp.mpf('0')
    for s, ex in phi_bar_ex.items():
        num = mp.quad(lambda q: Phi_can(s, q, x), [0, 1], method='gauss-legendre', maxdegree=7)
        err = abs(num - ex)
        if err > mp.mpf('1e-25'):
            print(f"    DEBUG s={s}: num={mp.nstr(num,25)} ex={mp.nstr(ex,25)} err={mp.nstr(err,4)}")
        max_pb_err = max(max_pb_err, err)
    assert max_pb_err < mp.mpf('1e-25')
    print(f"  Phi_bar_s^can(x={float(x)}) all 6 slices max err = {mp.nstr(max_pb_err, 4)}")

# Green/Stokes flux check on [-1,1] x [0,1] at (2,3)
flux_boundary = F_mean(5, 6) - (1 + J_val + (5 + 6 - 3) / 2 * E0)
print(f"  Green/Stokes flux A_bar_1^can(2,3) - A_bar_-1^can(2,3) = {mp.nstr(flux_boundary, 22)}")


# ============================================================================
# PART III: Psi-Potential Theorem, Unit-Square Volumes & Deformed Sophomore's Dream
# ============================================================================
print("\n" + "=" * 72)
print("PART III: PSI-POTENTIAL, VOLUMES & DEFORMED SOPHOMORE'S DREAM")
print("=" * 72)

def Psi_pot(s, q, y):
    s = mp.mpf(s); q = mp.mpf(q); y = mp.mpf(y)
    if s == 1:
        return (1 - q) / 2 * y**2 + q * y
    if s == 0:
        return y**(2 - q) / (2 - q)
    if s == -1:
        return y / q - (1 - q) / q**2 * mp.log((1 - q) + q * y)
    if s == mp.mpf('0.5'):
        return (1 - q)**2 / 2 * y**2 + mp.mpf(4) / 3 * q * (1 - q) * y**(mp.mpf('1.5')) + q**2 * y
    if s == mp.mpf('-0.5'):
        p = 1 - q
        w = p + q * mp.sqrt(y)
        return 2 / q**4 * (w**2 / 2 - 3 * p * w + 3 * p**2 * mp.log(w) + p**3 / w)
    if s == -2:
        return mp.sqrt((1 - q) + q * y**2) / q
    if s == 2:
        return mp.mpf('0.5') * y * mp.sqrt((1 - q) * y**2 + q) + q / (2 * mp.sqrt(1 - q)) * mp.asinh(mp.sqrt((1 - q) / q) * y)
    raise ValueError(s)

# III.1 Psi-potential formula for int_{b1}^{b2} M_{s,q}^{can}(a,b) db
max_psi_err = mp.mpf('0')
for s in [2, 1, mp.mpf('0.5'), 0, mp.mpf('-0.5'), -1, -2]:
    q = mp.mpf('0.4'); a = mp.mpf('1.7'); b1 = mp.mpf('0.2'); b2 = mp.mpf('1.3')
    num = mp.quad(lambda b: M_can(s, q, a, b), [b1, b2], maxdegree=6)
    ex = (Psi_pot(s, q, M_can(s, q, a, b2)) - Psi_pot(s, q, M_can(s, q, a, b1))) / Phi_can(s, q, a)
    max_psi_err = max(max_psi_err, abs(num - ex))
assert max_psi_err < mp.mpf('1e-24')
print(f"  Psi-potential formula across all 7 slices max err = {mp.nstr(max_psi_err, 4)}")

# L'Hopital regularity check at a -> e_{1,q}
q_t = mp.mpf('0.6')
eq_t = e_can(1, q_t)
eps = mp.mpf('1e-12')
a_near = eq_t + eps
psi_near = (Psi_pot(1, q_t, a_near) - Psi_pot(1, q_t, eq_t)) / Phi_can(1, q_t, a_near)
print(f"  L'Hopital limit a -> e_0.6: |ratio - e_0.6| = {mp.nstr(abs(psi_near - eq_t), 4)} (O(eps))")

# III.2 1D reduction of V_M(1, q) vs 2D quadrature
def V_M_1D(q):
    q = mp.mpf(q)
    if q == 0:
        return mp.mpf('0.25')
    if q == 1:
        return mp.log(2)
    eq = e_can(1, q)
    def integrand(a):
        if abs(a - eq) < mp.mpf('1e-13'):
            return eq
        return ((1 - q) / 2 * (a**2 - eq**2) + q * (a - eq)) / ((1 - q) * a + q * mp.log(a))
    # Split at eq for clean smoothness
    return mp.quad(integrand, [0, eq, 1], maxdegree=7)

# Direct 2D check at q = 0.5
v_m_1d_half = V_M_1D(mp.mpf('0.5'))
v_m_2d_half = mp.quad(lambda a, b: M_can(1, mp.mpf('0.5'), a, b), [0, 1], [0, 1], maxdegree=6)
assert abs(v_m_1d_half - v_m_2d_half) < mp.mpf('1e-18')
print(f"  V_M(1, 0.5) = {mp.nstr(v_m_1d_half, 24)}  |1D - 2D| = {mp.nstr(abs(v_m_1d_half - v_m_2d_half), 4)}")

# III.3 Closed forms at s = -1 for V_M^{BC}, V_M^{can}, V_A^{can}, V_A^{deg}
def Lambda2(z):
    """Entire function Lambda2(z) = sum_{n>=1} (2^n - 1)/(n * n!) z^n = int_1^{e^z} (v-1)/ln(v) dv."""
    return mp.nsum(lambda n: (mp.mpf(2)**n - 1) / (n * mp.factorial(n)) * z**n, [1, mp.inf])

for q in [mp.mpf('0.25'), mp.mpf('0.5'), mp.mpf('0.75')]:
    c = q * (1 - q)
    # V_M^BC(-1, q)
    vm_bc_ex = -(1 - q) / q - Lambda2(mp.log(1 - q)) / q**2
    vm_bc_num = mp.quad(lambda a: -(1 - q) / q + (a - 1) / mp.log((1 - q) + q * a), [0, 1], maxdegree=7)
    # V_M^can(-1, q)
    vm_can_ex = -(1 - q) / q + mp.exp(-2 * c) / q**2 * (Lambda2(c) - Lambda2(c + mp.log(1 - q)))
    eq_m1 = e_can(-1, q)
    vm_can_num = mp.quad(lambda a: (Psi_pot(-1, q, a) - Psi_pot(-1, q, eq_m1)) / Phi_can(-1, q, a), [0, eq_m1, 1], maxdegree=7)
    # V_A^can(-1, q)
    va_can_ex = ((1 - q / 2)**2 * mp.exp(c) - (1 - q)) / q
    va_can_num = mp.quad(lambda a, b: A_can(-1, q, a, b), [0, 1], [0, 1], maxdegree=5)
    assert abs(vm_bc_ex - vm_bc_num) < mp.mpf('1e-24')
    assert abs(vm_can_ex - vm_can_num) < mp.mpf('1e-24')
    assert abs(va_can_ex - va_can_num) < mp.mpf('1e-22')
    print(f"  s=-1 q={float(q)}: V_M^BC err={mp.nstr(abs(vm_bc_ex-vm_bc_num),3)}, V_M^can err={mp.nstr(abs(vm_can_ex-vm_can_num),3)}, V_A^can err={mp.nstr(abs(va_can_ex-va_can_num),3)}")

# 3D integrals at s = -1
vol3_A_m1_can_ex = 1 + J_val - mp.mpf(7) / 8 * E0
vol3_A_m1_can_num = mp.quad(lambda q: ((1 - q / 2)**2 * mp.exp(q * (1 - q)) - (1 - q)) / q, [0, 1], maxdegree=7)
vol3_A_m1_deg_ex = 4 - mp.mpf(21) / 4 * mp.log(2)
vol3_A_m1_deg_num = mp.quad(lambda q: (1 - mp.mpf(7) / 4 * q + mp.mpf(7) / 4 * q**2) / (1 + q)**2, [0, 1], maxdegree=7)
assert abs(vol3_A_m1_can_ex - vol3_A_m1_can_num) < mp.mpf('1e-26')
assert abs(vol3_A_m1_deg_ex - vol3_A_m1_deg_num) < mp.mpf('1e-26')
print(f"  3D Vol A_-1^can = {mp.nstr(vol3_A_m1_can_ex, 22)} (err={mp.nstr(abs(vol3_A_m1_can_ex-vol3_A_m1_can_num),3)})")
print(f"  3D Vol A_-1^deg = {mp.nstr(vol3_A_m1_deg_ex, 22)} (err={mp.nstr(abs(vol3_A_m1_deg_ex-vol3_A_m1_deg_num),3)})")

# III.4 Rank-0 lse_h double integral
print("  Rank-0 lse_h unit-square volumes:")
for label, h in [("h=1", mp.mpf(1)), ("h=1/ln2", 1 / mp.log(2)), ("h=2/ln2 (Ben)", 2 / mp.log(2))]:
    ex_lse = mp.mpf(2) / 3 + mp.pi**2 / 6 * h**2 - 2 * h**3 * (mp.mpf(3) / 4 * mp.zeta(3) + mp.polylog(3, -mp.exp(-1 / h)))
    num_lse = mp.mpf(2) / 3 + 2 * h * mp.quad(lambda t: (1 - t) * mp.log(1 + mp.exp(-t / h)), [0, 1], maxdegree=7)
    assert abs(ex_lse - num_lse) < mp.mpf('1e-26')
    print(f"    {label:14s}: V_0(h) = {mp.nstr(ex_lse, 22)}  err={mp.nstr(abs(ex_lse-num_lse),3)}")

# III.5 Unit-square volumes V_A(1,q), V_M(1,q) table, endpoint slopes, and 3D strip volumes
print("  Unit-square volume curves V_A(1,q) and V_M(1,q):")
mp.mp.dps = 20

# Precompute 20-point Gauss-Legendre nodes/weights on [0, 1] for ultra-fast smooth integration
def gl_nodes_weights(n):
    # Roots of Legendre P_n on [-1, 1] via Newton, mapped to [0, 1]
    xs = []
    ws = []
    for k in range(1, n + 1):
        x = mp.cos(mp.pi * (k - mp.mpf('0.25')) / (n + mp.mpf('0.5')))
        for _ in range(12):
            p0 = mp.mpf(1); p1 = x
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = n * (x * p1 - p0) / (x**2 - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < mp.mpf('1e-28') if mp.mp.dps >= 25 else abs(dx) < mp.mpf('1e-18'):
                break
        w = 2 / ((1 - x**2) * dp**2)
        xs.append((x + 1) / 2)
        ws.append(w / 2)
    return xs, ws

GL16_X, GL16_W = gl_nodes_weights(16)
GL24_X, GL24_W = gl_nodes_weights(24)

def V_A_1_fast(q, xs=GL16_X, ws=GL16_W):
    q = mp.mpf(q)
    if q == 0:
        return mp.mpf(1)
    if q == 1:
        return mp.mpf('0.25')
    al = (1 - q) / q
    tot = mp.mpf(0)
    n = len(xs)
    for i in range(n):
        a = xs[i]; wi = ws[i]
        ea = mp.exp(al * a)
        # Diagonal term
        tot += wi * wi * mp.lambertw(al * a * a * ea * ea) / al
        # Off-diagonal (factor 2 by symmetry)
        for j in range(i + 1, n):
            b = xs[j]
            tot += 2 * wi * ws[j] * mp.lambertw(al * a * b * ea * mp.exp(al * b)) / al
    return tot

def V_M_1D_fast(q, xs=GL24_X, ws=GL24_W):
    q = mp.mpf(q)
    if q == 0:
        return mp.mpf('0.25')
    if q == 1:
        return mp.log(2)
    eq = e_can(1, q)
    # Split [0, eq] and [eq, 1] with GL nodes (smooth everywhere except weak 1/ln(a) at a=0 handled by a=t^2)
    # On [0, eq]: substitute a = eq * t^4 (da = 4*eq*t^3 dt) to smooth the 1/ln(a) endpoint
    tot1 = mp.mpf(0)
    for t, w in zip(xs, ws):
        a = eq * t**4
        val = ((1 - q) / 2 * (a**2 - eq**2) + q * (a - eq)) / ((1 - q) * a + q * mp.log(a))
        tot1 += w * val * (4 * eq * t**3)
    tot2 = mp.mpf(0)
    for t, w in zip(xs, ws):
        a = eq + (1 - eq) * t
        val = ((1 - q) / 2 * (a**2 - eq**2) + q * (a - eq)) / ((1 - q) * a + q * mp.log(a))
        tot2 += w * val * (1 - eq)
    return tot1 + tot2

# Verify V_A_1_fast against GL24 at q=0.5 and V_M_1D_fast against v_m_1d_half
va_half_16 = V_A_1_fast(mp.mpf('0.5'), GL16_X, GL16_W)
va_half_24 = V_A_1_fast(mp.mpf('0.5'), GL24_X, GL24_W)
print(f"    V_A(1,0.5) GL16 vs GL24 diff = {mp.nstr(abs(va_half_16 - va_half_24), 3)}")
print(f"    V_M(1,0.5) fast vs exact diff = {mp.nstr(abs(V_M_1D_fast(mp.mpf('0.5')) - v_m_1d_half), 3)}")

for q in [mp.mpf('0'), mp.mpf('0.25'), mp.mpf('0.5'), mp.mpf('0.75'), mp.mpf('1')]:
    va = V_A_1_fast(q, GL24_X, GL24_W)
    vm = V_M_1D(q)
    print(f"    q={float(q):4.2f}: V_A(1,q) = {mp.nstr(va, 16)},  V_M(1,q) = {mp.nstr(vm, 16)}")

# Endpoint slopes of V_A(1,q) and V_M(1,q)
dq = mp.mpf('1e-5')
s_va0_ex = -mp.mpf('0.5') - 2 * mp.log(2)
s_va1_ex = -mp.mpf(2) / 9
s_vm0_ex = mp.mpf(3) / 2
s_vm1_ex = mp.mpf(5) / 2 * mp.log(3) - 2 * mp.log(2) - 1
s_va0_num = (V_A_1_fast(dq, GL24_X, GL24_W) - 1) / dq
s_va1_num = (mp.mpf('0.25') - V_A_1_fast(1 - dq, GL24_X, GL24_W)) / dq
s_vm0_num = (V_M_1D_fast(dq) - mp.mpf('0.25')) / dq
s_vm1_num = (mp.log(2) - V_M_1D_fast(1 - dq)) / dq
print(f"  Endpoint slopes (FD dq=1e-5):")
print(f"    V_A'(0+) = {mp.nstr(s_va0_ex, 12)} (num {mp.nstr(s_va0_num, 7)})")
print(f"    V_A'(1-) = {mp.nstr(s_va1_ex, 12)} (num {mp.nstr(s_va1_num, 7)})")
print(f"    V_M'(0+) = {mp.nstr(s_vm0_ex, 12)} (num {mp.nstr(s_vm0_num, 7)})")
print(f"    V_M'(1-) = {mp.nstr(s_vm1_ex, 12)} (num {mp.nstr(s_vm1_num, 7)})")

# 3D strip volumes at s = 1 (using GL24 in q, with q = t^2 substitution near q=0 for smoothness)
vol3_VA1 = mp.fsum([w * 2 * t * V_A_1_fast(t * t, GL16_X, GL16_W) for t, w in zip(GL24_X, GL24_W)])
vol3_VM1 = mp.fsum([w * 2 * t * V_M_1D_fast(t * t, GL24_X, GL24_W) for t, w in zip(GL24_X, GL24_W)])
print(f"  3D Strip-1 Volume int_0^1 V_A(1,q) dq = {mp.nstr(vol3_VA1, 14)}")
print(f"  3D Strip-2 Volume int_0^1 V_M(1,q) dq = {mp.nstr(vol3_VM1, 14)}")

# 3D Strip-2 volumes at s = -1, 0, 1
def V_M_can_s(s, q):
    s = mp.mpf(s); q = mp.mpf(q)
    if q == 0:
        return mp.mpf('0.25')
    if q == 1:
        return mp.log(2)
    if s == -1:
        c = q * (1 - q)
        return -(1 - q) / q + mp.exp(-2 * c) / q**2 * (Lambda2(c) - Lambda2(c + mp.log(1 - q)))
    if s == 0:
        z = 1 - q
        eq0 = (1 - z**2)**(1 / z)
        tot1 = mp.fsum([w * eq0 * ((eq0 * t)**(2 - q) - eq0**(2 - q)) / ((2 - q) * (z + ((eq0 * t)**z - 1) / z)) for t, w in zip(GL16_X, GL16_W)])
        tot2 = mp.fsum([w * (1 - eq0) * ((eq0 + (1 - eq0) * t)**(2 - q) - eq0**(2 - q)) / ((2 - q) * (z + ((eq0 + (1 - eq0) * t)**z - 1) / z)) for t, w in zip(GL16_X, GL16_W)])
        return tot1 + tot2
    if s == 1:
        return V_M_1D_fast(q)
    # s = +0.5 or -0.5 via Psi-potential 1D reduction
    eqs = e_can(s, q)
    psi_e = Psi_pot(s, q, eqs)
    tot1 = mp.fsum([w * 2 * eqs * t * (Psi_pot(s, q, eqs * t * t) - psi_e) / Phi_can(s, q, eqs * t * t) for t, w in zip(GL16_X, GL16_W)])
    tot2 = mp.fsum([w * (1 - eqs) * (Psi_pot(s, q, eqs + (1 - eqs) * t) - psi_e) / Phi_can(s, q, eqs + (1 - eqs) * t) for t, w in zip(GL16_X, GL16_W)])
    return tot1 + tot2

vol3_VM_m1   = mp.fsum([w * V_M_can_s(-1, q) for q, w in zip(GL16_X, GL16_W)])
vol3_VM_m05  = mp.fsum([w * V_M_can_s(mp.mpf('-0.5'), q) for q, w in zip(GL16_X, GL16_W)])
vol3_VM_0    = mp.fsum([w * 2 * t * V_M_can_s(0, t * t) for t, w in zip(GL16_X, GL16_W)])
vol3_VM_p05  = mp.fsum([w * 2 * t * V_M_can_s(mp.mpf('0.5'), t * t) for t, w in zip(GL16_X, GL16_W)])
vol4_VM_boole = (2 / mp.mpf(90)) * (7 * vol3_VM_m1 + 32 * vol3_VM_m05 + 12 * vol3_VM_0 + 32 * vol3_VM_p05 + 7 * vol3_VM1)
print(f"  3D Strip-2 Volumes: s=-1: {mp.nstr(vol3_VM_m1,12)}, s=-0.5: {mp.nstr(vol3_VM_m05,12)}, s=0: {mp.nstr(vol3_VM_0,12)}, s=0.5: {mp.nstr(vol3_VM_p05,12)}, s=1: {mp.nstr(vol3_VM1,12)}")
print(f"  4D Strip-2 Volume int_{{-1}}^1 int_0^1 V_M^can(s,q) dq ds (Boole 5-slice) = {mp.nstr(vol4_VM_boole, 12)} (avg = {mp.nstr(vol4_VM_boole/2, 12)})")

# III.6 Deformed Sophomore's Dream I(s, q) = int_0^1 M_{s,q}(x, x) dx
mp.mp.dps = 30
print("\n  Deformed Sophomore's Dream I(s, q):")

# Incomplete gamma series for I^{BC}(-1, q)
def I_BC_m1_series(q, N=45):
    q = mp.mpf(q); p = 1 - q
    total = -p / q
    lp = -mp.log(p)
    for n in range(N):
        ap1 = (n + 2) * q - 1  # q * (alpha + 1)
        if abs(ap1) < mp.mpf('1e-25'):
            term = (-1)**n * lp**(n + 1) / ((n + 1) * mp.factorial(n) * q**(n + 2))
        else:
            z = (ap1 / q) * lp
            g_ratio = mp.gammainc(n + 1, 0, z) / mp.factorial(n)
            term = (-1)**n / (ap1**(n + 1)) * (1 / q) * g_ratio
        total += term
    return total

for q in [mp.mpf('0.25'), mp.mpf('0.5'), mp.mpf('0.75'), mp.mpf('0.9')]:
    ser = I_BC_m1_series(q, N=45)
    num = mp.quad(lambda x: M_BC(-1, q, x, x), [0, 1], maxdegree=7)
    assert abs(ser - num) < mp.mpf('1e-24'), f"I_BC_-1 mismatch at q={q}: {abs(ser-num)}"
    print(f"    I^BC(-1, {float(q):4.2f}) = {mp.nstr(num, 20)}  |series - quad| = {mp.nstr(abs(ser-num), 3)}")

# Exact rational Beta sequence at s = 0, q = 1 - 1/m
print("  Exact rational Beta sequence at s=0, q = 1 - 1/m:")
for m in [1, 2, 3, 5, 10]:
    q = 1 - mp.mpf(1) / m
    rat_can = mp.fsum([
        mp.binomial(m, k) * (1 - mp.mpf(1) / m**2)**(m - k) * mp.beta(k + mp.mpf(k) / m + 1, m - k + 1)
        for k in range(m + 1)
    ])
    rat_bc = mp.fsum([
        mp.binomial(m, k) * mp.beta(k + mp.mpf(k) / m + 1, m - k + 1)
        for k in range(m + 1)
    ])
    num_can = mp.quad(lambda x: M_can(0, q, x, x), [0, 1], maxdegree=7)
    num_bc  = mp.quad(lambda x: M_BC(0, q, x, x), [0, 1], maxdegree=7)
    assert abs(rat_can - num_can) < mp.mpf('1e-26') and abs(rat_bc - num_bc) < mp.mpf('1e-26')
    print(f"    m={m:2d} (q={float(q):.3f}): I^can = {mp.nstr(rat_can, 18)}, I^BC = {mp.nstr(rat_bc, 18)}, err={mp.nstr(max(abs(rat_can-num_can),abs(rat_bc-num_bc)),3)}")
assert abs(mp.mpf(341) / 560 - mp.quad(lambda x: M_can(0, mp.mpf('0.5'), x, x), [0, 1], maxdegree=7)) < mp.mpf('1e-27')
assert abs(mp.mpf(341) / 420 - mp.quad(lambda x: M_BC(0, mp.mpf('0.5'), x, x), [0, 1], maxdegree=7)) < mp.mpf('1e-27')

# Table of I^can(s, q) at s in {-1, 0, 1}
print("  Table of I^can(s, q) = int_0^1 M_{s,q}^can(x, x) dx:")
for q in [mp.mpf('0'), mp.mpf('0.25'), mp.mpf('0.5'), mp.mpf('0.75'), mp.mpf('1')]:
    vals = [mp.quad(lambda x: M_can(s, q, x, x), [0, 1], maxdegree=6) for s in [-1, 0, 1]]
    print(f"    q={float(q):4.2f}: s=-1: {mp.nstr(vals[0],16)} | s=0: {mp.nstr(vals[1],16)} | s=1: {mp.nstr(vals[2],16)}")

# Endpoint derivatives of I(1, q)
I1_slope0_ex = mp.mpf(7) / 4
I1_slope1_ex = mp.nsum(lambda n: (-1)**n * (mp.mpf(2)**n / (n + 1)**(n + 1) - 1 / (n + 3)**(n + 1)), [0, mp.inf])
dq = mp.mpf('1e-7')
I1_0 = mp.mpf(1) / 3
I1_1 = mp.nsum(lambda m: (-1)**(m - 1) / mp.mpf(m)**m, [1, mp.inf])
I1_slope0_num = (mp.quad(lambda x: M_can(1, dq, x, x), [0, 1], maxdegree=6) - I1_0) / dq
I1_slope1_num = (I1_1 - mp.quad(lambda x: M_can(1, 1 - dq, x, x), [0, 1], maxdegree=6)) / dq
print(f"  I(1,q) slopes: q=0+ exact={mp.nstr(I1_slope0_ex,12)} (num {mp.nstr(I1_slope0_num,8)}), q=1- exact={mp.nstr(I1_slope1_ex,12)} (num {mp.nstr(I1_slope1_num,8)})")

# Rank-averaged Sophomore's Dream int_0^1 I(1, q) dq = int_0^1 F(x^2, x^x) dx (fast GL24)
def F_mean_gl(u, v, xs=GL24_X, ws=GL24_W):
    if u == v:
        return u
    return v - (v - u) * mp.fsum([w * ((u + (v - u) * t) - u) / (((u + (v - u) * t) - u) - mp.log((u + (v - u) * t) / v)) for t, w in zip(xs, ws)])

# x = t^2 near 0 to handle mild x^x log singularity cleanly
I1_bar_a = mp.fsum([w * 2 * t * F_mean_gl((t * t)**2, (t * t)**(t * t)) for t, w in zip(GL24_X, GL24_W)])
I1_bar_b = mp.fsum([w1 * 2 * t1 * mp.fsum([w2 * 2 * t2 * M_can(1, t1 * t1, t2 * t2, t2 * t2) for t2, w2 in zip(GL24_X, GL24_W)]) for t1, w1 in zip(GL24_X, GL24_W)])
print(f"  Rank-averaged Sophomore's Dream int_0^1 I(1,q) dq = {mp.nstr(I1_bar_a, 16)}  |F-method - 2D| = {mp.nstr(abs(I1_bar_a - I1_bar_b), 3)}")

# Box-Cox s-monotonicity reversal check at (2,3) vs (0.5, 0.5)
print("  Box-Cox s-monotonicity reversal check:")
for a, b in [(2, 3), (mp.mpf('0.5'), mp.mpf('0.5'))]:
    vals_bc = [mp.fsum([w * A_BC(s, q, a, b) for q, w in zip(GL16_X, GL16_W)]) for s in [-1, 0, 1]]
    print(f"    A_bar_s^BC({float(a)},{float(b)}): s=-1: {mp.nstr(vals_bc[0],14)}, s=0: {mp.nstr(vals_bc[1],14)}, s=1: {mp.nstr(vals_bc[2],14)}")


# ============================================================================
# PART IV: Complex Contour & Period Integrals (s=1, s=0, s=-1, Elliptic)
# ============================================================================
print("\n" + "=" * 72)
print("PART IV: COMPLEX CONTOUR & ELLIPTIC LEGENDRE-CIRCLE INTEGRALS")
print("=" * 72)

# IV.1 Construction A (s=1) branch point q_1 at (2, 3), Puiseux c_1, uniformizer residue & jump integral
S23 = mp.mpf(5); P23 = mp.mpf(6)
def br_eq_s1(q, k=1):
    y = -q / (1 - q)
    return (1 - q) * (y - S23) + q * (mp.log(y / P23) + 2j * mp.pi * k)

q1 = mp.findroot(lambda q: br_eq_s1(q, 1), S23 / (2j * mp.pi), tol=mp.mpf('1e-28'), maxsteps=50)
y1 = -q1 / (1 - q1)
c1 = mp.sqrt(2 * (S23 - y1)) / (1 - q1)
print(f"  s=1 (2,3) branch point q_1 = {mp.nstr(q1, 16)}")
print(f"  Exact Puiseux coeff c_1    = {mp.nstr(c1, 16)}")

# Track A_{1,q}(2,3) around a double loop q(theta) = q1 + eps * exp(i*theta), theta in [0, 4*pi]
def solve_A1_near(q, y_init, k=1):
    # Solve (1-q)*(y - S23) + q*(log(y/P23) + 2*pi*i*k) = 0 with branch tracking via Newton
    y = y_init
    for _ in range(25):
        # Use continuous log branch relative to y_init
        lg = mp.log(y / y_init) + mp.log(y_init / P23)
        # Wait: simplify using exact exp form: (y/P23)*exp((1-q)/q * (y-S23)) = 1
        al = (1 - q) / q
        f = (y / P23) * mp.exp(al * (y - S23)) - 1
        if abs(f) < mp.mpf('1e-27'):
            return y
        fp = (1 / P23) * (1 + al * y) * mp.exp(al * (y - S23))
        y -= f / fp
    return y

eps_br = mp.mpf('1e-4')
N_steps = 256
# Start on sheet +: y(0) approx y1 + c1 * sqrt(eps_br)
y_cur = solve_A1_near(q1 + eps_br, y1 + c1 * mp.sqrt(eps_br))
y_start = y_cur
# Compute double-loop residue (1/(2pi i)) oint y dq / (q - q1)^{3/2} and single-loop integral int y dq
res_sum = mp.mpc(0)
single_int = mp.mpc(0)
dth = 4 * mp.pi / N_steps
for j in range(N_steps):
    th_mid = (j + mp.mpf('0.5')) * dth
    q_mid = q1 + eps_br * mp.exp(1j * th_mid)
    y_cur = solve_A1_near(q_mid, y_cur)
    dq_val = 1j * eps_br * mp.exp(1j * th_mid) * dth
    t_mid = mp.sqrt(eps_br) * mp.exp(0.5j * th_mid)
    res_sum += y_cur * dq_val / (t_mid**3)
    if j < N_steps // 2:
        single_int += y_cur * dq_val
res_val = res_sum / (2j * mp.pi)
# Check against 2*c1 (up to sign choice of sqrt)
err_res = min(abs(res_val - 2 * c1), abs(res_val + 2 * c1))
c1_signed = res_val / 2
jump_asymp = -mp.mpf(4) / 3 * c1_signed * eps_br**(mp.mpf('1.5'))
rel_err_jump = abs(single_int - jump_asymp) / abs(jump_asymp)
assert err_res < mp.mpf('1e-10') and rel_err_jump < mp.mpf('1e-3')
print(f"  Double-loop uniformizer residue = {mp.nstr(res_val, 14)}, |res - 2c_1| = {mp.nstr(err_res, 3)}")
print(f"  Single-loop jump integral = {mp.nstr(single_int, 12)}, rel diff from -(4/3)c_1 eps^(3/2) = {mp.nstr(rel_err_jump, 3)}")

# IV.2 s=-1 degeneracy gauge residue at q = -1: exact 8(a+b) - 5ab - 12
for a, b in [(2, 3), (3, mp.mpf('1.5')), (2, 2)]:
    S = a + b; P = a * b
    R_deg = mp.mpf('0.5')
    # Trapezoidal rule on circle around q = -1 (spectrally accurate for analytic functions!)
    M_pts = 64
    circ_sum = mp.mpc(0)
    for j in range(M_pts):
        th = 2 * mp.pi * j / M_pts
        q = -1 + R_deg * mp.exp(1j * th)
        fval = (S + (P + 2 * S - 4) * q + (3 * P - 3 * S + 4) * q**2) / (1 + q)**2
        circ_sum += fval * (1j * R_deg * mp.exp(1j * th))
    res_num = circ_sum / (M_pts * 1j)  # (2pi / M) / (2pi i) = 1 / (M i)
    res_ex = 8 * S - 5 * P - 12
    assert abs(res_num - res_ex) < mp.mpf('1e-26')
    print(f"  s=-1 deg residue at ({float(a):.2g},{float(b):.2g}): exact={mp.nstr(res_ex,10)}, err={mp.nstr(abs(res_num-res_ex),3)}")

# IV.3 s=0 Box-Cox loop integral around zero z0 of 2^z + 3^z - 1 = 0
z0 = mp.findroot(lambda z: 2**z + 3**z - 1, mp.mpc('0.64', '6.50'), tol=mp.mpf('1e-28'), maxsteps=50)
eps_bc = mp.mpf('0.05')
N_bc = 256
# Track log(2^z + 3^z - 1) continuously around |z - z0| = eps_bc
z_init = z0 + eps_bc
log_f = mp.log(2**z_init + 3**z_init - 1)
loop_int_bc = mp.mpc(0)
dth_bc = 2 * mp.pi / N_bc
for j in range(N_bc):
    th0 = j * dth_bc
    th_mid = (j + mp.mpf('0.5')) * dth_bc
    z_mid = z0 + eps_bc * mp.exp(1j * th_mid)
    f_mid = 2**z_mid + 3**z_mid - 1
    # Update log_f continuously
    dlog = mp.log(f_mid) - log_f
    dlog -= 2j * mp.pi * mp.nint(mp.im(dlog) / (2 * mp.pi))
    log_f = log_f + dlog
    y_mid = mp.exp(log_f / z_mid)
    dz_val = 1j * eps_bc * mp.exp(1j * th_mid) * dth_bc
    loop_int_bc += y_mid * (-dz_val)  # dq = -dz
print(f"  s=0 BC (2,3) single-loop integral around z_0 = {mp.nstr(loop_int_bc, 12)} (nonzero: |val|={mp.nstr(abs(loop_int_bc), 4)})")
assert abs(loop_int_bc) > mp.mpf('1e-3')

# IV.4 Elliptic Legendre-circle exterior Cauchy integrals on rhombic lattice Lambda = 2Z + (1 + 0.5i)Z
print("\n  Elliptic Legendre-circle exterior Cauchy moments (rhombic T=0.5):")
# Using standard q-series via mpmath jtheta for fast, 30-digit Weierstrass wp and zeta
w1 = mp.mpf(1)
w2 = mp.mpc('0.5', '0.25')  # 2*w1 = 2, 2*w2 = 1 + 0.5i -> Area = 4*Im(w1*w2) = 1.0
tau = w2 / w1
q_nome = mp.exp(1j * mp.pi * tau)

# Precompute theta constants at z=0
th1p0 = mp.jtheta(1, 0, q_nome, 1)
th1ppp0 = mp.jtheta(1, 0, q_nome, 3)
th20 = mp.jtheta(2, 0, q_nome)
th30 = mp.jtheta(3, 0, q_nome)
th40 = mp.jtheta(4, 0, q_nome)
# eta1 = -pi^2 / (12 w1) * (th1'''(0)/th1'(0))
eta1 = -(mp.pi**2 / (12 * w1)) * (th1ppp0 / th1p0)
eta2 = (eta1 * w2 - mp.pi * 1j / 2) / w1
Area_L = 4 * mp.im(mp.conj(w1) * w2)
G2_star = eta1 / w1 - mp.pi / (4 * w1**2 * mp.im(tau))

def ell_zeta(u):
    z = mp.pi * u / (2 * w1)
    return (eta1 / w1) * u + (mp.pi / (2 * w1)) * mp.jtheta(1, z, q_nome, 1) / mp.jtheta(1, z, q_nome, 0)

def ell_wp(u):
    z = mp.pi * u / (2 * w1)
    t1 = mp.jtheta(1, z, q_nome, 0)
    t1p = mp.jtheta(1, z, q_nome, 1)
    t1pp = mp.jtheta(1, z, q_nome, 2)
    # -d/du (zeta(u)) = -eta1/w1 - (pi/(2w1))^2 * (t1''*t1 - t1'^2)/t1^2
    return -eta1 / w1 - (mp.pi / (2 * w1))**2 * (t1pp * t1 - t1p**2) / (t1**2)

def ell_wpp(u):
    # Numerical 4th-order complex derivative is tiny; use exact jtheta derivatives
    z = mp.pi * u / (2 * w1)
    t1 = mp.jtheta(1, z, q_nome, 0)
    t1p = mp.jtheta(1, z, q_nome, 1)
    t1pp = mp.jtheta(1, z, q_nome, 2)
    t1ppp = mp.jtheta(1, z, q_nome, 3)
    # d/dz ((t1pp*t1 - t1p^2)/t1^2) = (t1ppp*t1^2 - 3*t1pp*t1p*t1 + 2*t1p^3)/t1^3
    return -(mp.pi / (2 * w1))**3 * (t1ppp * t1**2 - 3 * t1pp * t1p * t1 + 2 * t1p**3) / (t1**3)

def solve_A_ell_alpha(alpha, a, b, y_init=None):
    c = a + b
    rhs = ell_zeta(a) + ell_zeta(b)
    y = c if y_init is None else y_init
    for _ in range(30):
        f = alpha * (y - c) - (ell_zeta(y) - rhs)
        if abs(f) < mp.mpf('1e-27'):
            return y
        fp = alpha + ell_wp(y)
        y -= f / fp
    return y

print(f"    Lattice Area = {mp.nstr(Area_L, 10)}, G2* = {mp.nstr(mp.re(G2_star), 14)}, Legendre radius = pi")

# Generic point (a, b) = (0.3, 0.4)
a_e = mp.mpf('0.3'); b_e = mp.mpf('0.4'); c_e = a_e + b_e
dz_e = ell_zeta(c_e) - ell_zeta(a_e) - ell_zeta(b_e)
wp_c = ell_wp(c_e)
wpp_c = ell_wpp(c_e)

# Exterior circle |alpha - G2*| = R_ext (strictly outside Legendre circle of radius pi and principal singularities)
R_ext = mp.mpf('40.0')
M_ell = 64
# Verify Legendre relation and zeta'(u) = -wp(u)
leg_err = abs(eta1 * w2 - eta2 * w1 - mp.pi * 1j / 2)
zprime_err = abs((ell_zeta(c_e + mp.mpf('1e-12')) - ell_zeta(c_e - mp.mpf('1e-12'))) / mp.mpf('2e-12') + ell_wp(c_e))
print(f"    Legendre err={mp.nstr(leg_err,3)}, zeta'+wp err={mp.nstr(zprime_err,3)}")
m0 = mp.mpc(0); m1 = mp.mpc(0); m2 = mp.mpc(0); m1_shift = mp.mpc(0)
y_prev = c_e
for j in range(M_ell):
    th = 2 * mp.pi * j / M_ell
    al = G2_star + R_ext * mp.exp(1j * th)
    y_val = solve_A_ell_alpha(al, a_e, b_e, y_prev)
    y_prev = y_val
    dal = 1j * R_ext * mp.exp(1j * th)  # d(alpha)/dtheta
    m0 += y_val * dal
    m1 += al * y_val * dal
    m1_shift += (al - G2_star) * y_val * dal
    m2 += al**2 * y_val * dal
m0 /= (M_ell * 1j); m1 /= (M_ell * 1j); m1_shift /= (M_ell * 1j); m2 /= (M_ell * 1j)

ex_m0 = dz_e
ex_m1 = -wp_c * dz_e
ex_m1_shift = -(wp_c + G2_star) * dz_e
ex_m2 = (wp_c**2 - mp.mpf('0.5') * wpp_c * dz_e) * dz_e

print(f"    Generic (0.3,0.4): m0 err={mp.nstr(abs(m0-ex_m0),3)}, m1 err={mp.nstr(abs(m1-ex_m1),3)}, m1_G2* err={mp.nstr(abs(m1_shift-ex_m1_shift),3)}, m2 err={mp.nstr(abs(m2-ex_m2),3)}")
assert abs(m0 - ex_m0) < mp.mpf('1e-24')
assert abs(m1 - ex_m1) < mp.mpf('1e-23')
assert abs(m1_shift - ex_m1_shift) < mp.mpf('1e-23')
assert abs(m2 - ex_m2) < mp.mpf('1e-21')

# s-plane contour around s = 0 (radius 0.02, strictly inside principal holomorphy disc)
eps_s = mp.mpf('0.02')
cs0 = mp.mpc(0); cs1 = mp.mpc(0); cs2 = mp.mpc(0)
y_prev = c_e
for j in range(M_ell):
    th = 2 * mp.pi * j / M_ell
    s_pt = eps_s * mp.exp(1j * th)
    al_pt = (1 - s_pt) / s_pt
    y_val = solve_A_ell_alpha(al_pt, a_e, b_e, y_prev)
    y_prev = y_val
    ds_val = 1j * eps_s * mp.exp(1j * th)
    cs0 += (y_val / s_pt) * ds_val
    cs1 += (y_val / s_pt**2) * ds_val
    cs2 += (y_val / s_pt**3) * ds_val
cs0 /= (M_ell * 1j); cs1 /= (M_ell * 1j); cs2 /= (M_ell * 1j)
assert abs(cs0 - c_e) < mp.mpf('1e-25')
assert abs(cs1 - dz_e) < mp.mpf('1e-24')
assert abs(cs2 - (1 - wp_c) * dz_e) < mp.mpf('1e-23')
print(f"    s-plane |s|=0.02:  c0 err={mp.nstr(abs(cs0-c_e),3)}, c1 err={mp.nstr(abs(cs1-dz_e),3)}, c2 err={mp.nstr(abs(cs2-(1-wp_c)*dz_e),3)}")

# Elliptic 2[r]2 = 4 point a0 (where wp''(a0) = 0, i.e., zeta(2a0) = 2zeta(a0))
a0 = mp.findroot(lambda u: ell_zeta(2 * u) - 2 * ell_zeta(u), mp.mpf('0.56'), tol=mp.mpf('1e-28'), maxsteps=40)
m0_deg = mp.mpc(0)
for j in range(M_ell):
    th = 2 * mp.pi * j / M_ell
    al = G2_star + R_ext * mp.exp(1j * th)
    y_val = solve_A_ell_alpha(al, a0, a0, 2 * a0)
    m0_deg += y_val * (1j * R_ext * mp.exp(1j * th))
m0_deg /= (M_ell * 1j)
assert abs(m0_deg) < mp.mpf('1e-27')
print(f"    Elliptic 2[r]2=4 point a0={mp.nstr(a0,14)}: exterior moment |m0| = {mp.nstr(abs(m0_deg), 3)}")


# ============================================================================
# PART V: Double Phi-Weighted Integrals via Omega_{s,q}
# ============================================================================
print("\n" + "=" * 72)
print("PART V: DOUBLE PHI-WEIGHTED INTEGRALS VIA OMEGA_{s,q}")
print("=" * 72)

def Omega_pot(s, q, y):
    s = mp.mpf(s); q = mp.mpf(q); y = mp.mpf(y)
    if s == 1:
        return (1 - q)**2 / 6 * y**3 + mp.mpf(3) / 4 * q * (1 - q) * y**2 + q**2 * y
    if s == 0:
        return y**(3 - 2 * q) / ((2 - q) * (3 - 2 * q))
    if s == -1:
        w = mp.log((1 - q) + q * y)
        return y / q**2 - (1 - q) / q**3 * w - (1 - q) / (2 * q**3) * w**2
    raise ValueError(s)

a1, a2 = mp.mpf('0.6'), mp.mpf('1.8')
b1, b2 = mp.mpf('0.5'), mp.mpf('1.4')
q_v = mp.mpf('0.4')

# Recompute 20-pt GL at 30 dps for Part V
GL20_30_X, GL20_30_W = gl_nodes_weights(20)
def quad2d_gl(f, x1, x2, y1, y2):
    dx = x2 - x1; dy = y2 - y1
    tot = mp.mpf(0)
    for tx, wx in zip(GL20_30_X, GL20_30_W):
        x = x1 + dx * tx
        for ty, wy in zip(GL20_30_X, GL20_30_W):
            y = y1 + dy * ty
            tot += wx * wy * f(x, y)
    return dx * dy * tot

for s in [1, 0, -1]:
    # Strip 1 double Phi-weighted integral
    num_A = quad2d_gl(lambda a, b: A_can(s, q_v, a, b) * Phi_prime(s, q_v, a) * Phi_prime(s, q_v, b), a1, a2, b1, b2)
    ex_A = (Omega_pot(s, q_v, A_can(s, q_v, a2, b2))
            - Omega_pot(s, q_v, A_can(s, q_v, a2, b1))
            - Omega_pot(s, q_v, A_can(s, q_v, a1, b2))
            + Omega_pot(s, q_v, A_can(s, q_v, a1, b1)))
    # Strip 2 double Phi-weighted integral
    num_M = quad2d_gl(lambda a, b: M_can(s, q_v, a, b) * Phi_can(s, q_v, a) * Phi_prime(s, q_v, a), a1, a2, b1, b2)
    ex_M = ((Omega_pot(s, q_v, M_can(s, q_v, a2, b2)) - Omega_pot(s, q_v, M_can(s, q_v, a1, b2))) / b2
            - (Omega_pot(s, q_v, M_can(s, q_v, a2, b1)) - Omega_pot(s, q_v, M_can(s, q_v, a1, b1))) / b1)
    # Strip 2 with b1 = 0 (L'Hopital boundary term)
    num_M0 = quad2d_gl(lambda a, b: M_can(s, q_v, a, b) * Phi_can(s, q_v, a) * Phi_prime(s, q_v, a), a1, a2, mp.mpf(0), b2)
    eq_s = e_can(s, q_v)
    ex_M0 = ((Omega_pot(s, q_v, M_can(s, q_v, a2, b2)) - Omega_pot(s, q_v, M_can(s, q_v, a1, b2))) / b2
             - Psi_pot(s, q_v, eq_s) * (Phi_can(s, q_v, a2) - Phi_can(s, q_v, a1)))
    assert abs(num_A - ex_A) < mp.mpf('1e-18')
    assert abs(num_M - ex_M) < mp.mpf('1e-18')
    assert abs(num_M0 - ex_M0) < mp.mpf('1e-18')
    print(f"  s={s:2d}: Strip1 err={mp.nstr(abs(num_A-ex_A),3)}, Strip2 err={mp.nstr(abs(num_M-ex_M),3)}, Strip2(b1=0) err={mp.nstr(abs(num_M0-ex_M0),3)}")

elapsed = time.perf_counter() - t0_total
print("\n" + "=" * 72)
print(f"ALL ASSERTIONS PASSED in {elapsed:.2f} s!")
print("=" * 72)
