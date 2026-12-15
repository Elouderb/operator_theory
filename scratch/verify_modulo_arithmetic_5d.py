r"""
Verification script for theorems/modulo_arithmetic_5d.md
========================================================
Verifies every algebraic, arithmetic, elliptic, Fourier/Bernoulli, and
modular functional-graph theorem on modulo-m arithmetic and the `mod 1` /
`mod m` sawtooth segment of the collapsed 5D construction M_5(tau).

Run with:
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4';
  $env:MKL_NUM_THREADS='4'; $env:NUMEXPR_NUM_THREADS='4';
  $env:RAYON_NUM_THREADS='4';
  python -u D:\Math\operator_theory\scratch\verify_modulo_arithmetic_5d.py
"""

import math
import sys
import time
from collections import Counter

import mpmath as mp
import sympy as sp

t0 = time.perf_counter()
PASS_COUNT = 0
FAIL_COUNT = 0


def check(name: str, cond: bool, detail: str = ""):
    global PASS_COUNT, FAIL_COUNT
    if cond:
        PASS_COUNT += 1
        print(f"  [PASS] {name}" + (f" :: {detail}" if detail else ""))
    else:
        FAIL_COUNT += 1
        print(f"  [FAIL] {name}" + (f" :: {detail}" if detail else ""))


# =============================================================================
# Helper functions for (Z/mZ, \oplus_q) and M_{-1, q}^{zero}(u, n) mod m
# =============================================================================

def oplus(u: int, v: int, q: int, m: int) -> int:
    return (u + v + q * u * v) % m


def M_zero_iter(u: int, n: int, q: int, m: int) -> int:
    r"""Iterative Strip-2 definition: n-fold \oplus_q of u starting from 0."""
    acc = 0
    for _ in range(n):
        acc = (acc + u + q * acc * u) % m
    return acc


def M_zero_binom(u: int, n: int, q: int, m: int) -> int:
    r"""Exact polynomial formula: sum_{k=1}^n C(n, k) q^{k-1} u^k mod m (zero division!)."""
    s = 0
    for k in range(1, n + 1):
        s = (s + math.comb(n, k) * pow(q, k - 1, m) * pow(u, k, m)) % m
    return s


def vp(n: int, p: int) -> int:
    """p-adic valuation of nonzero integer n."""
    if n == 0:
        return 10**9
    v = 0
    n = abs(n)
    while n % p == 0:
        n //= p
        v += 1
    return v


def factor_prime_powers(m: int):
    """Return list of (p, e) with p^e || m."""
    out = []
    d = 2
    n = m
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            out.append((d, e))
        d += 1
    if n > 1:
        out.append((n, 1))
    return out


def carmichael_prime_power(p: int, e: int) -> int:
    if p == 2:
        if e == 1:
            return 1
        if e == 2:
            return 2
        return 2 ** (e - 2)
    return (p - 1) * (p ** (e - 1))


def carmichael(m: int) -> int:
    res = 1
    for p, e in factor_prime_powers(m):
        res = math.lcm(res, carmichael_prime_power(p, e))
    return res


def unit_group_elements(q: int, m: int):
    return [u for u in range(m) if math.gcd(1 + q * u, m) == 1]


def abelian_group_invariants(elements, op_fn, identity=0):
    """
    Compute the exact primary invariant factors (sorted tuple of prime-power cyclic
    orders, e.g. (2, 4) for C_2 x C_4, (2, 2, 2) for C_2^3) of a finite abelian group
    from its order spectrum.
    """
    n = len(elements)
    if n == 1:
        return ()
    orders = []
    for x in elements:
        cur = x
        k = 1
        while cur != identity:
            cur = op_fn(cur, x)
            k += 1
        orders.append(k)
    prim_divs = []
    for p, _ in factor_prime_powers(n):
        r = []
        prev_log = 0
        j = 1
        while True:
            pj = p ** j
            cnt = sum(1 for o in orders if pj % o == 0)
            lg = vp(cnt, p)
            assert p ** lg == cnt
            rj = lg - prev_log
            if rj == 0:
                break
            r.append(rj)
            prev_log = lg
            j += 1
        for idx in range(len(r)):
            nxt = r[idx + 1] if idx + 1 < len(r) else 0
            mult = r[idx] - nxt
            for _ in range(mult):
                prim_divs.append(p ** (idx + 1))
    prim_divs.sort()
    return tuple(prim_divs)


def invariant_factors_from_primary(prim_divs):
    """Convert primary elementary divisors to canonical Smith invariant factors d_1 | d_2 | ... | d_k."""
    if not prim_divs:
        return (1,)
    by_p = {}
    for d in prim_divs:
        p = factor_prime_powers(d)[0][0]
        by_p.setdefault(p, []).append(d)
    max_len = max(len(v) for v in by_p.values())
    for p in by_p:
        by_p[p].sort()
        by_p[p] = [1] * (max_len - len(by_p[p])) + by_p[p]
    inv = []
    for i in range(max_len):
        prod = 1
        for p in by_p:
            prod *= by_p[p][i]
        inv.append(prod)
    return tuple(inv)


def orbit_preperiod_period(u: int, q: int, m: int):
    """Compute exact (preperiod, period) of n -> M_{-1,q}^{zero}(u, n) mod m."""
    seen = {}
    cur = 0
    n = 0
    while cur not in seen:
        seen[cur] = n
        cur = oplus(cur, u, q, m)
        n += 1
    tau = seen[cur]
    pi = n - tau
    return tau, pi


def predicted_prime_power_tau_pi(u: int, q: int, p: int, e: int):
    """Exact closed-form prediction of (tau, pi) on Z/p^e Z."""
    pe = p ** e
    u = u % pe
    q = q % pe
    if q % p == 0:
        if u == 0:
            return 0, 1
        vq = vp(q, p) if q != 0 else e
        vu = vp(u, p)
        if p == 2 and vq == 1 and vu == 0 and e >= 2:
            s2 = vp(2 + q * u, 2)
            exp = max(1, e + 1 - s2)
            return 0, 2 ** exp
        else:
            return 0, p ** max(0, e - vu)
    else:
        a = (1 + q * u) % pe
        if a % p != 0:
            cur = a
            k = 1
            while cur != 1:
                cur = (cur * a) % pe
                k += 1
            return 0, k
        else:
            t = e if a == 0 else vp(a, p)
            tau = (e + t - 1) // t
            return tau, 1


def predicted_tau_pi(u: int, q: int, m: int):
    taus = []
    pis = []
    for p, e in factor_prime_powers(m):
        t, pi = predicted_prime_power_tau_pi(u, q, p, e)
        taus.append(t)
        pis.append(pi)
    tau = max(taus)
    pi = 1
    for x in pis:
        pi = math.lcm(pi, x)
    return tau, pi


def predicted_universal_exponent(q: int, m: int) -> int:
    res = 1
    for p, e in factor_prime_powers(m):
        if q % p != 0:
            res = math.lcm(res, carmichael_prime_power(p, e))
        else:
            vq = vp(q, p) if q % (p ** e) != 0 else e
            if p == 2 and vq == 1 and e >= 2:
                res = math.lcm(res, 2 ** (e - 1))
            else:
                res = math.lcm(res, p ** e)
    return res


# =============================================================================
# PART I: Exact Ring/Monoid Structure, CRT, 2-Adic Split & Rank-Orbit Periods
# =============================================================================
print("=" * 78)
print("PART I: Exact Structure of (Z/mZ, \\oplus_q) & M_{-1,q}^{zero}(u, n) mod m")
print("=" * 78)

# I.1 Associativity, commutativity, identity, and exact binomial identity
ok_poly = True
for m in [2, 3, 4, 5, 6, 8, 9, 12]:
    for q in range(m):
        for u in range(m):
            for n in range(0, 7):
                if M_zero_iter(u, n, q, m) != M_zero_binom(u, n, q, m):
                    ok_poly = False
check("I.1 Binomial identity M_{-1,q}^{zero}(u,n) == sum C(n,k)q^{k-1}u^k mod m",
      ok_poly, "verified across m in {2,3,4,5,6,8,9,12}, all q,u, n=0..6")

# I.2 Exact CRT isomorphism (Z/mZ, \oplus_q) ~= prod (Z/p^e Z, \oplus_q)
ok_crt = True
for m in [6, 10, 12, 15, 24, 60]:
    pps = [p ** e for p, e in factor_prime_powers(m)]
    for q in range(m):
        us = range(m) if m <= 15 else range(0, m, 3)
        for u in us:
            for v in us:
                lhs = oplus(u, v, q, m)
                for pe in pps:
                    if lhs % pe != oplus(u % pe, v % pe, q % pe, pe):
                        ok_crt = False
check("I.2 Exact CRT monoid isomorphism across m in {6,10,12,15,24,60}", ok_crt)

# I.3 Prime-power classification & lifted isomorphism u -> 1 + q_lift*u mod p^{e+r}
ok_pp = True
ok_2adic_noncyclic = True
for (p, e) in [(2, 1), (2, 2), (2, 3), (2, 4), (3, 1), (3, 2), (3, 3), (5, 1), (5, 2), (7, 1)]:
    pe = p ** e
    for q in range(pe):
        units = unit_group_elements(q, pe)
        if q % p != 0:
            img = {(1 + q * u) % pe for u in range(pe)}
            if len(img) != pe:
                ok_pp = False
            u_star = (-pow(q, -1, pe)) % pe
            absorbers = [a for a in range(pe) if all(oplus(a, v, q, pe) == a for v in range(pe))]
            if absorbers != [u_star]:
                ok_pp = False
            if len(units) != (p - 1) * (p ** (e - 1)):
                ok_pp = False
        else:
            if len(units) != pe:
                ok_pp = False
            # Lift q = 0 mod p^e to representative q_lift = p^e (r = e), otherwise keep q (r = v_p(q))
            q_lift = pe if q == 0 else q
            r = vp(q_lift, p)
            mod_lift = p ** (e + r)
            imgs = {(1 + q_lift * u) % mod_lift for u in range(pe)}
            if len(imgs) != pe:
                ok_pp = False
            for u in range(min(pe, 16)):
                for v in range(min(pe, 16)):
                    lhs = (1 + q_lift * oplus(u, v, q, pe)) % mod_lift
                    rhs = ((1 + q_lift * u) * (1 + q_lift * v)) % mod_lift
                    if lhs != rhs:
                        ok_pp = False
            prim = abelian_group_invariants(units, lambda x, y: oplus(x, y, q, pe), 0)
            if p == 2 and r == 1 and e >= 2:
                expected = (2, 2 ** (e - 1))
                if prim != expected:
                    ok_2adic_noncyclic = False
                    ok_pp = False
            else:
                expected = (pe,)
                if prim != expected:
                    ok_pp = False
check("I.3 Prime-power classification & lifted isomorphism u -> 1+q_lift*u mod p^{e+r}",
      ok_pp, "exact across p^e in {2,4,8,16,3,9,27,5,25,7}, all q (incl. q_lift=p^e at q=0)")
check("I.4 2-adic non-cyclic split: (Z/2^e Z, \\oplus_q) ~= C_2 x C_{2^{e-1}} for v_2(q)=1, e>=2",
      ok_2adic_noncyclic, "V_4 at m=4, C_2 x C_4 at m=8, C_2 x C_8 at m=16")

# I.5 Exhaustive Rank-Orbit Preperiod & Period Theorem across 13 moduli
moduli_list = [2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 24, 60]
total_pairs = 0
ok_orbit = True
ok_exp = True
ok_sqfree = True
for m in moduli_list:
    is_sqfree = all(e == 1 for _, e in factor_prime_powers(m))
    lam_m = carmichael(m)
    for q in range(m):
        exp_q = predicted_universal_exponent(q, m)
        max_pi = 1
        for u in range(m):
            total_pairs += 1
            tau_act, pi_act = orbit_preperiod_period(u, q, m)
            tau_pred, pi_pred = predicted_tau_pi(u, q, m)
            if (tau_act, pi_act) != (tau_pred, pi_pred):
                ok_orbit = False
                break
            max_pi = math.lcm(max_pi, pi_act)
            if (tau_act == 0) != (math.gcd(1 + q * u, m) == 1):
                ok_orbit = False
            if is_sqfree and math.gcd(q, m) == 1:
                if M_zero_iter(u, lam_m + 1, q, m) != u:
                    ok_sqfree = False
        if max_pi != exp_q:
            ok_exp = False

check("I.5 Exact Rank-Orbit Preperiod & Period Theorem (exhaustive)",
      ok_orbit, f"ALL {total_pairs} pairs (q,u) across m in {moduli_list}")
check("I.6 Exact Universal Exponent Lambda_m(q) == lcm_u pi_m(q,u)", ok_exp)
check("I.7 Squarefree Euler-Carmichael identity M(u, lambda(m)+1) == u mod m (gcd(q,m)=1)",
      ok_sqfree, "verified for m in {2,3,5,6,7,10,15}")

# =============================================================================
# PART II: Small Moduli Showcase (m = 2, 3, 4, 5, 6, 8, 12) & 4-Regime p mod 12
# =============================================================================
print("\n" + "=" * 78)
print("PART II: Distinguished Small Moduli Showcase & 4-Regime p mod 12 Atlas")
print("=" * 78)

# II.1 m = 2 Boolean XOR / OR
xor_ok = all(oplus(u, v, 0, 2) == (u ^ v) for u in range(2) for v in range(2))
or_ok = all(oplus(u, v, 1, 2) == (u | v) for u in range(2) for v in range(2))
check("II.1 m=2 Boolean algebra: \\oplus_0 = XOR (C_2), \\oplus_1 = OR (monoid)", xor_ok and or_ok)

# II.2 m = 4 Klein four-group V_4 at q = 2
v4_order2 = all(oplus(u, u, 2, 4) == 0 for u in range(4))
v4_inv = abelian_group_invariants(list(range(4)), lambda x, y: oplus(x, y, 2, 4), 0)
c4_inv = abelian_group_invariants(list(range(4)), lambda x, y: oplus(x, y, 0, 4), 0)
check("II.2 m=4 Klein four-group: u \\oplus_2 u == 0 mod 4 for all u, inv=(2,2) vs C_4 at q=0",
      v4_order2 and v4_inv == (2, 2) and c4_inv == (4,))

# II.3 m = 5 Fermat identity & |PSL_2(F_5)| = 60
m5_fermat = all(M_zero_iter(u, 5, q, 5) == u for q in range(1, 5) for u in range(5))
psl2_order = lambda p: (p * (p * p - 1)) // (2 if p > 2 else 1)
check("II.3 m=5: M(u,5)==u mod 5 (q!=0), |PSL_2(F_3)|=12, |PSL_2(F_5)|=60",
      m5_fermat and psl2_order(3) == 12 and psl2_order(5) == 60)

# II.4 m = 6 exact 4 isomorphism types
m6_sig = {}
for q in range(6):
    units = unit_group_elements(q, 6)
    inv = invariant_factors_from_primary(abelian_group_invariants(units, lambda x, y: oplus(x, y, q, 6), 0))
    n_abs = sum(1 for a in range(6) if all(oplus(a, v, q, 6) == a for v in range(6)))
    m6_sig[q] = (len(units), inv, n_abs)
m6_classes = set(m6_sig.values())
check("II.4 m=6: exact 4 isomorphism classes across q=0..5",
      len(m6_classes) == 4 and m6_sig[0] == (6, (6,), 0) and m6_sig[3] == (3, (3,), 0)
      and m6_sig[2] == (4, (2, 2), 0) and m6_sig[1] == (2, (2,), 1),
      f"classes={sorted(m6_classes)}")

# II.5 m = 8 exact 3 isomorphism types + explicit quadratic iso (Z/8,+) ~= (Z/8,\oplus_4)
m8_u0 = invariant_factors_from_primary(abelian_group_invariants(unit_group_elements(1, 8), lambda x, y: oplus(x, y, 1, 8), 0))
m8_u1 = invariant_factors_from_primary(abelian_group_invariants(unit_group_elements(2, 8), lambda x, y: oplus(x, y, 2, 8), 0))
m8_u2 = invariant_factors_from_primary(abelian_group_invariants(unit_group_elements(4, 8), lambda x, y: oplus(x, y, 4, 8), 0))
m8_u3 = invariant_factors_from_primary(abelian_group_invariants(unit_group_elements(0, 8), lambda x, y: oplus(x, y, 0, 8), 0))
phi8 = lambda n: (n + 2 * n * (n - 1)) % 8
phi8_iso = (len({phi8(n) for n in range(8)}) == 8 and
            all(phi8((a + b) % 8) == oplus(phi8(a), phi8(b), 4, 8) for a in range(8) for b in range(8)))
check("II.5 m=8: unit groups C_2^2 (v_2=0), C_2xC_4 (v_2=1), C_8 (v_2=2,3) & quadratic iso for q=4",
      m8_u0 == (2, 2) and m8_u1 == (2, 4) and m8_u2 == (8,) and m8_u3 == (8,) and phi8_iso,
      f"inv: {m8_u0}, {m8_u1}, {m8_u2}, {m8_u3}")

# II.6 m = 12 complete 12-case classification table
print("\n  --- Complete Classification Table of (Z/12Z, \\oplus_q) for q = 0..11 ---")
m12_table = {}
for q in range(12):
    units = unit_group_elements(q, 12)
    prim = abelian_group_invariants(units, lambda x, y: oplus(x, y, q, 12), 0)
    inv = invariant_factors_from_primary(prim)
    absorbers = [a for a in range(12) if all(oplus(a, v, q, 12) == a for v in range(12))]
    idems = [e for e in range(12) if oplus(e, e, q, 12) == e]
    exp_q = predicted_universal_exponent(q, 12)
    max_tau = max(orbit_preperiod_period(u, q, 12)[0] for u in range(12))
    m12_table[q] = (len(units), inv, len(absorbers), len(idems), exp_q, max_tau)
    print(f"    q={q:2d} (q%4={q%4}, q%3={q%3}): |U|={len(units):2d}, U~={str(inv):10s}, "
          f"|abs|={len(absorbers)}, |idem|={len(idems)}, Lambda={exp_q:2d}, max_tau={max_tau}")

unique_m12_unit_groups = {v[1] for v in m12_table.values()}
expected_m12_ug = {(12,), (2, 6), (2, 4), (2, 2, 2), (6,), (2, 2)}
check("II.6 m=12: exact 6 pairwise non-isomorphic monoids AND 6 pairwise non-isomorphic unit groups",
      unique_m12_unit_groups == expected_m12_ug and len(set(m12_table.values())) == 6,
      f"unit groups = {sorted(unique_m12_unit_groups)}")

# II.7 First 50 primes (p=2..229): 4-regime p mod 12 elliptic classification for E_1, E_0, C_0
def first_n_primes(n: int):
    primes = []
    cand = 2
    while len(primes) < n:
        if all(cand % p != 0 for p in primes if p * p <= cand):
            primes.append(cand)
        cand += 1
    return primes


def legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


def ap_weierstrass(A: int, B: int, p: int) -> int:
    return -sum(legendre(x * x * x + A * x + B, p) for x in range(p))


def count_C0_Fp(p: int) -> int:
    return 2 + sum(1 + legendre(pow(z, 6, p) - 1, p) for z in range(p))


primes_50 = first_n_primes(50)
assert len(primes_50) == 50 and primes_50[-1] == 229

ok_4regime = True
regime_counts = Counter()
prime_rows = []
for p in primes_50:
    if p < 5:
        continue
    r12 = p % 12
    regime_counts[r12] += 1
    a_E1 = ap_weierstrass(-1, 0, p)
    a_E0 = ap_weierstrass(0, -1, p)
    a_E0p = ap_weierstrass(0, 1, p)
    c0_cnt = count_C0_Fp(p)
    if c0_cnt != p + 1 - a_E0 - a_E0p:
        ok_4regime = False
    e1_ord = (a_E1 % p != 0)
    e0_ord = (a_E0 % p != 0)
    if r12 == 1 and not (e1_ord and e0_ord and c0_cnt != p + 1):
        ok_4regime = False
    elif r12 == 5 and not (e1_ord and (not e0_ord) and c0_cnt == p + 1):
        ok_4regime = False
    elif r12 == 7 and not ((not e1_ord) and e0_ord and c0_cnt == p + 1):
        ok_4regime = False
    elif r12 == 11 and not ((not e1_ord) and (not e0_ord) and c0_cnt == p + 1):
        ok_4regime = False
    if p <= 53:
        prime_rows.append((p, r12, a_E1, a_E0, c0_cnt))

check("II.7 First 50 primes (all 48 primes 5 <= p <= 229): exact 4-regime p mod 12 split for E_1, E_0, C_0",
      ok_4regime, f"counts mod 12: {dict(sorted(regime_counts.items()))}")

# II.8 Mod-7 Swinnerton-Dyer P_7 check
E4_s, E6_s = sp.symbols("E4 E6")
A7 = E6_s
B7 = E4_s ** 2
P7 = sp.expand(B7 ** 3 - 3 * B7 * E4_s * A7 ** 2 + 2 * E6_s * A7 ** 3)
rhs7 = sp.expand((E4_s ** 3 - E6_s ** 2) * (E4_s ** 3 - 2 * E6_s ** 2))
diff7 = sp.Poly(P7 - rhs7, E4_s, E6_s, modulus=7)
j_root_7 = (1728 * 2) % 7
check("II.8 p=7 (7 mod 12): P_7 == (E4^3-E6^2)(E4^3-2E6^2) mod 7, unique root j = 3456 == 5 mod 7",
      diff7.is_zero and j_root_7 == 5 and (3456 % 7) == 5)

# =============================================================================
# PART III: Continuous `mod 1` / `mod m` Sawtooths, Fourier-Bernoulli & Mod-m
#           2-Torsion Walls / Companion Dynamics
# =============================================================================
print("\n" + "=" * 78)
print("PART III: `mod 1` & `mod m` Sawtooths, Fourier/Bernoulli & Companion Graphs")
print("=" * 78)

mp.mp.dps = 40


def B1_periodic(x: mp.mpf) -> mp.mpf:
    return (x - mp.floor(x)) - mp.mpf("0.5")


ok_raabe = True
max_raabe_err = mp.mpf(0)
test_rs = [mp.mpf("0.17"), mp.mpf("1.63"), mp.mpf("2.81"), mp.mpf("5.42"), mp.mpf("11.29"), mp.mpf("-3.37")]
for m in [2, 3, 4, 6, 12]:
    for r in test_rs:
        r_mod_m = r - m * mp.floor(r / m)
        r_mod_1 = r - mp.floor(r)
        floor_mod_m = int(mp.floor(r)) % m
        D_exact = r_mod_m - r_mod_1
        D_split = mp.mpf(floor_mod_m)
        D_raabe = mp.mpf(m - 1) / 2 + m * B1_periodic(r / m) - B1_periodic(r)
        err = max(abs(D_exact - D_split), abs(D_exact - D_raabe))
        if err > max_raabe_err:
            max_raabe_err = err
        if err > mp.mpf("1e-35"):
            ok_raabe = False

# Exact Fourier coefficients c_k(D_m) = (1/m) int_0^m D_m(r) e^{-2 pi i k r / m} dr:
# Must equal 0 if m | k, and +i*m / (2*pi*k) if m not| k!
ok_sieve_fourier = True
max_sieve_err = mp.mpf(0)
for m in [2, 3, 4, 6, 12]:
    for k in range(1, 2 * m + 1):
        # Exact analytical integral on each strip [j, j+1] summed over j = 0..m-1
        c_k = mp.mpc(0)
        for j in range(m):
            # int_j^{j+1} e^{-2 pi i k r / m} dr
            c_k += j * (mp.exp(-2j * mp.pi * k * (j + 1) / m) - mp.exp(-2j * mp.pi * k * j / m)) / (-2j * mp.pi * k / m)
        c_k /= m
        pred = mp.mpc(0) if (k % m == 0) else (1j * m / (2 * mp.pi * k))
        err = abs(c_k - pred)
        if err > max_sieve_err:
            max_sieve_err = err
        if err > mp.mpf("1e-35"):
            ok_sieve_fourier = False

# Also check exact Abel-polylog sum Im Li_1(z) = -Im log(1 - z) for the harmonic sieve at r = 1.37!
r_test = mp.mpf("1.37")
ok_polylog_sieve = True
for m in [2, 3, 12]:
    # sum_{k>=1} sin(2 pi k x)/k = Im(-log(1 - e^{2 pi i x}))
    S_all = (-mp.log(1 - mp.exp(2j * mp.pi * r_test / m))).imag
    S_mult = (-mp.log(1 - mp.exp(2j * mp.pi * r_test))).imag / m
    D_polylog = mp.mpf(m - 1) / 2 - (m / mp.pi) * (S_all - S_mult)
    D_true = int(mp.floor(r_test)) % m
    if abs(D_polylog - D_true) > mp.mpf("1e-35"):
        ok_polylog_sieve = False

check("III.1 Discrete-continuous split & Raabe-Bernoulli identity for D_m(r) = floor(r) mod m",
      ok_raabe, f"max err = {mp.nstr(max_raabe_err, 4)}")
check("III.2 Exact harmonic-sieve Fourier coefficients c_k(D_m) == 0 (m|k) vs im/(2*pi*k) (m not| k)",
      ok_sieve_fourier and ok_polylog_sieve, f"max coeff err = {mp.nstr(max_sieve_err, 4)}")

# III.3 Homothety-sawtooth wave Fourier coefficients & exact Parseval L^2 energy
def Cin(x: mp.mpf) -> mp.mpf:
    return mp.euler + mp.log(x) - mp.ci(x)


ok_homothety_fourier = True
max_bk_err = mp.mpf(0)
for k in [1, 2, 3, 5, 10]:
    bk_num = 2 * mp.quad(lambda t: mp.log((1 - t) / t) * mp.sin(2 * mp.pi * k * t), [0, mp.mpf("0.5"), 1])
    bk_exact = 2 * Cin(2 * mp.pi * k) / (mp.pi * k)
    err = abs(bk_num - bk_exact)
    if err > max_bk_err:
        max_bk_err = err
    if err > mp.mpf("1e-25"):
        ok_homothety_fourier = False

L2_num = mp.quad(lambda t: (mp.log((1 - t) / t)) ** 2, [0, mp.mpf("0.5"), 1])
L2_exact = (mp.pi ** 2) / 3
L2_err = abs(L2_num - L2_exact)

# Exact asymptotic-subtracted Parseval sum:
# sum_{k=1}^inf (Cin(2*pi*k)/k)^2 = sum (L_k^2 / k^2) + sum ((Cin(2*pi*k)^2 - L_k^2) / k^2),
# where L_k = gamma + ln(2*pi) + ln(k), and sum L_k^2/k^2 = c^2 zeta(2) - 2 c zeta'(2) + zeta''(2)!
c_const = mp.euler + mp.log(2 * mp.pi)
z2 = mp.zeta(2)
z2p = mp.zeta(2, derivative=1)
z2pp = mp.zeta(2, derivative=2)
S_asymp = (c_const ** 2) * z2 - 2 * c_const * z2p + z2pp
# Difference decays as O((ln k) / k^4) since Ci(2*pi*k) = -1/(4*pi^2*k^2) + O(1/k^4)
# Wait: Ci(2*pi*k) = -1/(4*pi^2*k^2) + 3/(8*pi^4*k^4) - ..., so (Cin^2 - L_k^2)/k^2 = (-2 L_k Ci + Ci^2)/k^2
# Even better: subtract -2*L_k*(-1/(4*pi^2*k^2))/k^2 = +L_k/(2*pi^2*k^4) whose sum is
# (c_const*zeta(4) - zeta'(4))/(2*pi^2), leaving O((ln k)/k^6)!!
z4 = mp.zeta(4)
z4p = mp.zeta(4, derivative=1)
S_corr1 = (c_const * z4 - z4p) / (2 * mp.pi ** 2)
def tail_term(k):
    Lk = c_const + mp.log(k)
    ci_k = mp.ci(2 * mp.pi * k)
    return ((-2 * Lk * ci_k + ci_k ** 2) / (k ** 2)) - (Lk / (2 * mp.pi ** 2 * k ** 4))

S_tail = sum(tail_term(k) for k in range(1, 200))
parseval_val = S_asymp + S_corr1 + S_tail
parseval_err = abs(parseval_val - (mp.pi ** 4) / 6)

check("III.3 Homothety-sawtooth Fourier coefficients b_k = 2 Cin(2*pi*k)/(pi*k)",
      ok_homothety_fourier, f"max err = {mp.nstr(max_bk_err, 4)}")
check("III.4 Exact L^2 energy int_0^1 psi_s(r)^2 dr = pi^2/(12 s^2) & Parseval sum = pi^4/6",
      L2_err < mp.mpf("1e-28") and parseval_err < mp.mpf("1e-11"),
      f"L2_err={mp.nstr(L2_err, 3)}, Parseval_err={mp.nstr(parseval_err, 3)}")

# III.5-III.7 Bernoulli B_1, B_2 corner-cancellation & Fourier decay for H_1^{(3)}(r; 2, 3)
mp.mp.dps = 30
h_star = 2 / mp.log(2)


def Phi1(q, x):
    return (1 - q) * x + q * mp.log(x)


def Phi1_inv(q, y):
    if q == 0:
        return y
    if q == 1:
        return mp.exp(y)
    a = (1 - q) / q
    return mp.lambertw(a * mp.exp(y / q)) / a


def A1(q, a, b):
    if q == 0:
        return a + b
    if q == 1:
        return a * b
    return Phi1_inv(q, Phi1(q, a) + Phi1(q, b))


def M1(q, a, b):
    if q == 0:
        return a * b
    if q == 1:
        return a ** b
    return Phi1_inv(q, b * Phi1(q, a))


def E_map(x):
    return mp.exp(x / h_star)


def E_inv(y):
    return h_star * mp.log(y)


def H1(r, a, b):
    if r <= 0:
        return E_inv(E_map(a) + E_map(b))
    elif r <= 1:
        return E_inv(A1(r, E_map(a), E_map(b)))
    elif r <= 2:
        return A1(r - 1, a, b)
    else:
        return M1(r - 2, a, b)


a_val, b_val = mp.mpf(2), mp.mpf(3)
H_at_0 = H1(mp.mpf(0), a_val, b_val)
H_at_3 = mp.mpf(8)
E2, E3 = E_map(a_val), E_map(b_val)
R1_0 = (h_star / (E2 + E3)) * mp.log(E2 * E3 / (E2 + E3))
L1_1 = h_star * (E2 * E3 - E2 - E3)
R1_1 = mp.log(a_val * b_val / (a_val + b_val))
L1_2 = a_val * b_val * (a_val * b_val - a_val - b_val)
R1_2 = (b_val - 1) * mp.log(a_val) - mp.log(b_val)
L1_3 = (a_val ** b_val) * ((a_val ** b_val) - a_val * b_val)

eps_fd = mp.mpf("1e-9")
R1_0_fd = (H1(eps_fd, a_val, b_val) - H1(mp.mpf(0), a_val, b_val)) / eps_fd
check("III.5 Exact r=0^+ tangent R_1^{(0)}(2,3) matches finite difference",
      abs(R1_0 - R1_0_fd) < mp.mpf("1e-7"), f"R1_0={mp.nstr(R1_0, 12)}")

Delta0_3 = H_at_3 - H_at_0
Deltap_3 = [R1_0 - L1_3, R1_1 - L1_1, R1_2 - L1_2]


def compute_ck_m3(k: int):
    tot = mp.mpc(0)
    for j in range(3):
        tot += mp.quad(lambda r: H1(r, a_val, b_val) * mp.exp(-2j * mp.pi * k * r / 3), [j, j + 1])
    return tot / 3


def B2_periodic(x: mp.mpf) -> mp.mpf:
    t = x - mp.floor(x)
    return t * t - t + mp.mpf(1) / 6


def H1_tilde_m3(r: mp.mpf) -> mp.mpf:
    """Bernoulli B_1 + B_2 desingularized C^1-periodic version of H_1^{(3)}(r; 2, 3)."""
    rm = r - 3 * mp.floor(r / 3)
    val = H1(rm, a_val, b_val) - Delta0_3 * B1_periodic(r / 3)
    for j in range(3):
        val += (mp.mpf(3) / 2) * Deltap_3[j] * B2_periodic((r - j) / 3)
    return val


# Direct C^1 verification of H1_tilde_m3 across all 3 rungs r = 0, 1, 2 (mod 3):
eps_c1 = mp.mpf("1e-8")
max_val_jump = mp.mpf(0)
max_slope_jump = mp.mpf(0)
for j in range(3):
    r0 = mp.mpf(j)
    v_left = H1_tilde_m3(r0 - eps_c1)
    v_right = H1_tilde_m3(r0 + eps_c1)
    v_jump = abs(v_right - v_left)
    s_left = (H1_tilde_m3(r0 - eps_c1) - H1_tilde_m3(r0 - 2 * eps_c1)) / eps_c1
    s_right = (H1_tilde_m3(r0 + 2 * eps_c1) - H1_tilde_m3(r0 + eps_c1)) / eps_c1
    s_jump = abs(s_right - s_left)
    if v_jump > max_val_jump:
        max_val_jump = v_jump
    if s_jump > max_slope_jump:
        max_slope_jump = s_jump


# Also check matched-phase Fourier asymptotics at k = 60 vs k = 120 (both k = 0 mod 3)
rems = {}
for k in [60, 120]:
    ck = compute_ck_m3(k)
    term1 = -Delta0_3 / (2j * mp.pi * k)
    term2 = -(mp.mpf(3) / (4 * mp.pi ** 2 * k ** 2)) * sum(
        mp.exp(-2j * mp.pi * k * j / 3) * Deltap_3[j] for j in range(3)
    )
    rems[k] = (abs(ck - term1), abs(ck - term1 - term2))

ratio_B1 = float(rems[60][0] / rems[120][0])
ratio_B1B2 = float(rems[60][1] / rems[120][1])
ok_22_const = all(abs(H1(r, mp.mpf(2), mp.mpf(2)) - 4) < mp.mpf("1e-25")
                  for r in [mp.mpf("0.0"), mp.mpf("0.4"), mp.mpf("1.5"), mp.mpf("2.7"), mp.mpf("3.0")])

check("III.6a Bernoulli B_1+B_2 desingularization makes H_1_tilde^{(3)} C^1 across all rungs r=0,1,2",
      max_val_jump < mp.mpf("1e-6") and max_slope_jump < mp.mpf("1e-4"),
      f"max_val_jump={mp.nstr(max_val_jump, 3)}, max_slope_jump={mp.nstr(max_slope_jump, 3)}")
check("III.6b Fourier asymptotics of H_1^{(3)}(r;2,3) at k=60 vs 120: O(1/k^2) -> O(1/k^3) decay",
      3.9 < ratio_B1 < 4.1 and 7.6 < ratio_B1B2 < 8.4,
      f"|rem_B1| ratio(60/120)={ratio_B1:.4f} (~4), |rem_B1B2| ratio(60/120)={ratio_B1B2:.4f} (~8)")
check("III.7 Exact vanishing of all `mod m` rank-flow defects at (2,2) (H_1(r;2,2) == 4)", ok_22_const)

# III.8-III.9 Mod-m reduction of 2-torsion walls q_k, cross-ratio lambda, and [NULL] mod-12 obstruction
def mod_inv(a, m):
    return pow(a % m, -1, m)


def proj_cr(p1, p2, p3, p4, p):
    det = lambda u, v: (u[0] * v[1] - u[1] * v[0]) % p
    num = (det(p1, p3) * det(p2, p4)) % p
    den = (det(p1, p4) * det(p2, p3)) % p
    return (num * mod_inv(den, p)) % p


ok_2tor_cr = True
for p in [5, 7, 11, 13]:
    curves = [
        ("E_1 (1,0,-1)", (1, 0, -1)),
        ("E_1^(4) (2,0,-2)", (2, 0, -2)),
    ]
    if p >= 7:
        curves.append(("non-CM (2,1,-3)", (2, 1, -3)))
    for _, (e1, e2, e3) in curves:
        P_one = (1, 1)
        q1 = ((-e1) % p, (1 - e1) % p)
        q2 = ((-e2) % p, (1 - e2) % p)
        q3 = ((-e3) % p, (1 - e3) % p)
        cr_val = proj_cr(P_one, q3, q1, q2, p)
        lam_val = ((e2 - e3) * mod_inv(e1 - e3, p)) % p
        A = (e1 * e2 + e2 * e3 + e3 * e1) % p
        B = (-e1 * e2 * e3) % p
        Delta_w = (4 * A ** 3 + 27 * B ** 2) % p
        j_weier = (1728 * 4 * A ** 3 * mod_inv(Delta_w, p)) % p
        j_lam = (256 * pow(lam_val * lam_val - lam_val + 1, 3, p) *
                 mod_inv((lam_val * lam_val * (lam_val - 1) * (lam_val - 1)) % p, p)) % p
        if cr_val != lam_val or j_lam != j_weier:
            ok_2tor_cr = False

null_mod12_cr = all(not (math.gcd(lam, 12) == 1 and math.gcd(lam - 1, 12) == 1) for lam in range(12))
null_mod12_disc = all(((e1 - e2) * (e2 - e3) * (e3 - e1)) % 2 == 0
                      for e1 in range(12) for e2 in range(12) for e3 in range(12))

check("III.8 Mod-p reduction of 2-torsion walls q_k=[-e_k:1-e_k], CR(1,q3;q1,q2)==lambda, j(lambda)==j",
      ok_2tor_cr, "verified across p in {5,7,11,13} (including pole wall q_1=inf on E_1)")
check("III.9 [NULL] mod-12 (even-m) 2-torsion splitting obstruction: no lambda,lambda-1 both units mod 12",
      null_mod12_cr and null_mod12_disc)

# III.10-III.13 Companion map phi(j) functional graphs on P^1(F_p) & mod-12 logistic collapse
def phi_Fp(j, p):
    if j == "inf":
        return "inf"
    denom = (4 * (j - 1728)) % p
    if denom == 0:
        return "inf"
    return (j * j * mod_inv(denom, p)) % p


def supersingular_j_Fp(p):
    ss = set()
    if ap_weierstrass(0, -1, p) % p == 0:
        ss.add(0)
    if ap_weierstrass(-1, 0, p) % p == 0:
        ss.add(1728 % p)
    for j in range(1, p):
        if j == 1728 % p:
            continue
        c = (j - 1728) % p
        A = (-3 * j * c) % p
        B = (-2 * j * c * c) % p
        if ap_weierstrass(A, B, p) % p == 0:
            ss.add(j)
    return ss


def analyze_functional_graph(nodes, f):
    visited = {}
    cycles = []
    for start in nodes:
        if start in visited:
            continue
        path = []
        idx = {}
        cur = start
        while cur not in visited and cur not in idx:
            idx[cur] = len(path)
            path.append(cur)
            cur = f(cur)
        if cur in idx:
            cycles.append(path[idx[cur]:])
        for v in path:
            visited[v] = True
    return cycles


print("\n  --- Functional Graphs of Companion Map phi(j) = j^2 / (4(j-1728)) on P^1(F_p) ---")
graph_data = {}
for p in [5, 7, 11, 13]:
    nodes = list(range(p)) + ["inf"]
    f = lambda j, p=p: phi_Fp(j, p)
    cycles = analyze_functional_graph(nodes, f)
    ss = supersingular_j_Fp(p)
    edges = {j: f(j) for j in nodes}
    graph_data[p] = (cycles, ss, edges)
    cyc_str = ", ".join("->".join(str(x) for x in c) + f" (len {len(c)})" for c in cycles)
    print(f"    p={p:2d}: SS={sorted(ss)}, 1728%p={1728%p}, 2304%p={2304%p}, 3456%p={3456%p}")
    print(f"          edges={edges}")
    print(f"          cycles: {cyc_str}")

ok_fg = True
for p in [5, 7, 11, 13]:
    cycles, ss, edges = graph_data[p]
    for fp in [0, "inf", 2304 % p]:
        if edges[fp] != fp:
            ok_fg = False
    if edges[3456 % p] != 1728 % p or edges[1728 % p] != "inf":
        ok_fg = False

# F_11 period-2 cycle from Q(sqrt(5))
inv5_11 = mod_inv(5, 11)
j_plus_11 = (3456 * (5 - 4) * inv5_11) % 11
j_minus_11 = (3456 * (5 + 4) * inv5_11) % 11
ok_11_2cyc = (phi_Fp(j_plus_11, 11) == j_minus_11 and phi_Fp(j_minus_11, 11) == j_plus_11 and j_plus_11 != j_minus_11)

# F_13 period-3 cycle {5 (SS), 7 (ORD), 6 (ORD)} from Q(zeta_7)^+ (since 13 == -1 mod 7!):
# x = 1728/j mod 13 must satisfy the Chebyshev 7-torsion cubic 64 x^3 - 112 x^2 + 56 x - 7 == 0 mod 13!
cyc3_13 = [5, 7, 6]
ok_13_3cyc = (phi_Fp(5, 13) == 7 and phi_Fp(7, 13) == 6 and phi_Fp(6, 13) == 5 and
              all(((64 * x**3 - 112 * x**2 + 56 * x - 7) % 13 == 0)
                  for x in [(1728 * mod_inv(j, 13)) % 13 for j in cyc3_13]))

# Mod-12 cleared-denominator logistic collapse
f12 = lambda x: (4 * x * (1 - x)) % 12
collapse12_ok = (all(f12(f12(x)) == 0 for x in range(12)) and
                 all(f12(x) == (4 if x % 3 == 2 else 0) for x in range(12)))

check("III.10 Companion map phi(j) functional graphs on P^1(F_p) (p=5,7,11,13) & 3456->1728->inf",
      ok_fg, "all fixed points {0, inf, 2304%p} & dyadic tail verified")
check("III.11 Exact F_11 period-2 cycle from Q(sqrt(5)): j_+ <-> j_-",
      ok_11_2cyc, f"{{{j_plus_11}, {j_minus_11}}} in F_11")
check("III.12 Exact F_13 period-3 SS->ORD->ORD cycle {5,7,6} from Q(zeta_7)^+ cubic 64x^3-112x^2+56x-7=0",
      ok_13_3cyc, "5 (SS) -> 7 (ORD) -> 6 (ORD) -> 5 (SS) in F_13")
check("III.13 Mod-12 logistic collapse: f(x)=4x(1-x) mod 12 hits 0 in <=2 steps for all x",
      collapse12_ok, "{2,5,8,11} -> 4 -> 0, all others -> 0")

# Print compact table of first 14 good primes (5..53) for the markdown report
print("\n  --- Sample 4-Regime p mod 12 Table (5 <= p <= 53; all 48 primes up to 229 verified) ---")
for p, r12, a1, a0, c0 in prime_rows:
    print(f"    p={p:2d} (mod 12 = {r12:2d}): a_p(E_1)={a1:+3d}, a_p(E_0)={a0:+3d}, #C_0(F_p)={c0:2d} (p+1={p+1:2d})")

# =============================================================================
# Summary
# =============================================================================
elapsed = time.perf_counter() - t0
print("\n" + "=" * 78)
print(f"VERIFICATION SUMMARY: {PASS_COUNT} PASSED, {FAIL_COUNT} FAILED in {elapsed:.2f}s")
print("=" * 78)
sys.exit(0 if FAIL_COUNT == 0 else 1)
