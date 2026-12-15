"""
Comprehensive high-precision verification script for Rank -1 operations
(both with and without the 2[r]2 = 4 degeneracy axiom).
Uses overflow-free top-level lse and certified asymptotic cutoff for
super-exponential towers so runtime is < 5 seconds at 60-digit precision.
"""
import mpmath as mp

mp.mp.dps = 60  # 60 decimal digits of precision


def E_c(c, x):
    return mp.power(c, x)


def E_c_inv(c, y):
    return mp.log(y) / mp.log(c)


def lse_c(c, x, y):
    """Overflow-free log_c(c^x + c^y) = max(x,y) + log_c(1 + c^{-|x-y|})."""
    m = max(x, y)
    d = abs(x - y)
    lc = mp.log(c)
    if d * lc > 300:
        return m
    return m + mp.log1p(mp.exp(-d * lc)) / lc


def iter_E(c, x, k):
    val = mp.mpf(x)
    for _ in range(k):
        val = mp.power(c, val)
    return val


def iter_E_inv(c, y, k):
    val = mp.mpf(y)
    lc = mp.log(c)
    for _ in range(k):
        val = mp.log(val) / lc
    return val


def op_neg_n(c, a, b, n):
    """
    Compute a[-n]_c b = E_c^{-n}(lse_c(E_c^n(a), E_c^n(b))).
    If at step j <= n, max(x_j, y_j) * ln(c) > 500, then by the MVT bound
    0 < M[-m]_c M - M <= (ln 2 / (ln c)^2) * exp(-M ln c) < 1e-200,
    so x_j[-(n-j)]_c y_j = max(x_j, y_j) to > 200 decimal digits, and
    pulling back j steps yields max(a, b) to > 150 digits.
    """
    c = mp.mpf(c)
    lc = mp.log(c)
    x = mp.mpf(a)
    y = mp.mpf(b)
    for j in range(n):
        if max(x, y) * lc > 500:
            return max(mp.mpf(a), mp.mpf(b))
        x = mp.power(c, x)
        y = mp.power(c, y)
    if max(x, y) * lc > 500:
        return max(mp.mpf(a), mp.mpf(b))
    val = lse_c(c, x, y)
    for _ in range(n):
        val = mp.log(val) / lc
    return val


def A_q(q, u, v):
    """Construction A operation on Strip 1->2."""
    alpha = (1 - q) / q
    return mp.lambertw(alpha * u * v * mp.exp(alpha * (u + v))) / alpha


def A_q_strip_neg1(q, a, b):
    """Strip -1->0 operation in base sqrt(2)."""
    s2 = mp.sqrt(2)
    u = iter_E(s2, a, 2)
    v = iter_E(s2, b, 2)
    return iter_E_inv(s2, A_q(q, u, v), 2)


def fixed_points(c):
    """Return (p1, p2) for 1 < c < e^(1/e)."""
    lc = mp.log(c)
    p1 = -mp.lambertw(-lc, k=0) / lc
    p2 = -mp.lambertw(-lc, k=-1) / lc
    return mp.re(p1), mp.re(p2)


def main():
    s2 = mp.sqrt(2)
    hstar = 2 / mp.log(2)
    eta = mp.exp(1 / mp.e)

    print("=" * 72)
    print("PART I: ZERATION OBSTRUCTION & RANK -1 SHIFT CHARACTERIZATION")
    print("=" * 72)

    def zer(a, b):
        return a + 2 if a == b else max(a, b) + 1

    for a in range(5):
        lhs1, arg1 = zer(a, a + 1), zer(a, a)
        lhs2, arg2 = zer(a, a + 2), zer(a, a + 1)
        assert arg1 == arg2 == a + 2 and lhs1 == a + 2 and lhs2 == a + 3
        print(f"  zer contradiction at a={a}: H_-1({a},{arg1}) must equal both {lhs1} and {lhs2}")

    # Verify Rank -1 lse-shift identity: A_Psi^{o(n-1)}(a,a) = lse_{h*}(a, h* ln(h* ln n))
    a_test = mp.mpf("1.37")
    for n in [2, 3, 4, 5]:
        lhs = iter_E_inv(s2, n * iter_E(s2, a_test, 2), 2)
        f_n = hstar * mp.log(hstar * mp.log(n))
        rhs = hstar * mp.log(mp.exp(a_test / hstar) + mp.exp(f_n / hstar))
        err = abs(lhs - rhs)
        assert err < mp.mpf("1e-50")
        print(f"  lse-shift check n={n}: |lhs - rhs| = {mp.nstr(err, 4)}")

    print("\n" + "=" * 72)
    print("PART II: RANK -1 AND STRIP -1->0 WITH 2[r]2 = 4 (BASE sqrt(2))")
    print("=" * 72)
    val_22 = op_neg_n(s2, 2, 2, 1)
    assert abs(val_22 - 4) < mp.mpf("1e-55")
    print(f"  2[-1]2 = {mp.nstr(val_22, 30)} (err = {mp.nstr(abs(val_22 - 4), 4)})")

    # Associativity check
    a, b, d = mp.mpf("-3.2"), mp.mpf("0.7"), mp.mpf("2.9")
    assoc_err = abs(op_neg_n(s2, op_neg_n(s2, a, b, 1), d, 1) -
                    op_neg_n(s2, a, op_neg_n(s2, b, d, 1), 1))
    assert assoc_err < mp.mpf("1e-50")
    print(f"  Associativity error: {mp.nstr(assoc_err, 4)}")

    # Diagonal formula a[-1]a = log_{sqrt(2)}(sqrt(2)^a + 2)
    for aval in [-10, -2, 0, 2, 4, 10]:
        lhs = op_neg_n(s2, aval, aval, 1)
        rhs = E_c_inv(s2, E_c(s2, aval) + 2)
        assert abs(lhs - rhs) < mp.mpf("1e-50")
    print(f"  Diagonal formula verified on 6 test points; (-100)[-1](-100) = {mp.nstr(op_neg_n(s2, -100, -100, 1), 25)}")

    # Strip -1->0 checks: 2[r]2 = 4 and degeneracy locus L_{-1}
    for q_str in ["0.1", "0.25", "0.5", "0.75", "0.9"]:
        q = mp.mpf(q_str)
        v22 = A_q_strip_neg1(q, 2, 2)
        assert abs(v22 - 4) < mp.mpf("1e-50")
    print("  Strip -1->0: A_q^{(-1)}(2,2) = 4 verified for 5 q-values to < 1e-50")

    for u_str in ["1.5", "2.0", "3.0", "5.0"]:
        u = mp.mpf(u_str)
        v = u / (u - 1)
        aa = iter_E_inv(s2, u, 2)
        bb = iter_E_inv(s2, v, 2)
        v_neg1 = op_neg_n(s2, aa, bb, 1)
        v_0 = op_neg_n(s2, aa, bb, 0)
        v_mid = A_q_strip_neg1(mp.mpf("0.37"), aa, bb)
        assert abs(v_neg1 - v_0) < mp.mpf("1e-50") and abs(v_mid - v_0) < mp.mpf("1e-50")
    print("  Strip -1->0 degeneracy locus L_{-1}: verified for 4 points to < 1e-50")

    # Image infimum on Strip -1->0: q where inf = 0 (A_q(1,1) = sqrt(2))
    q0 = (2 - s2) / (2 - s2 + mp.log(s2))
    inf_q0 = iter_E_inv(s2, A_q(q0, 1, 1), 2)
    assert abs(inf_q0) < mp.mpf("1e-50")
    print(f"  Strip -1->0 image infimum = 0 at q0 = {mp.nstr(q0, 15)}, check = {mp.nstr(inf_q0, 4)}")

    # Image infima m_n = E^{-n-1}(2 t_n) for base sqrt(2)
    print("  Base sqrt(2) image infima m_n = inf im([-n]):")
    for n in [1, 2, 3, 5, 10, 20, 40]:
        tn = iter_E(s2, 0, n)
        mn = iter_E_inv(s2, 2 * tn, n + 1)
        print(f"    n={n:2d}: t_n={mp.nstr(tn, 12):>14s}, m_n={mp.nstr(mn, 15):>18s}, 4-m_n={mp.nstr(4 - mn, 6)}")

    print("\n" + "=" * 72)
    print("PART II.3: THE r -> -infty LIMIT WITH 2[r]2 = 4 (BASE sqrt(2))")
    print("=" * 72)
    mu2_s2 = 1 / (2 * mp.log(2))
    print(f"  Multipliers at base sqrt(2): lambda_1 = ln 2 = {mp.nstr(mp.log(2), 10)}, "
          f"mu_2 = 1/(2 ln 2) = {mp.nstr(mu2_s2, 10)}, product = {mp.nstr(mp.log(2)*mu2_s2, 10)}")

    test_pairs_s2 = [
        ("(-10, -5) [both < 2]", -10, -5, mp.mpf(4), mp.mpf("0.5")),
        ("(1, 1) [both < 2]", 1, 1, mp.mpf(4), mp.mpf("0.5")),
        ("(2, 2) [fixed]", 2, 2, mp.mpf(4), None),
        ("(3, 3) [both in (2,4)]", 3, 3, mp.mpf(4), mp.mpf("0.5")),
        ("(1, 3) [straddling 2]", 1, 3, mp.mpf(4), mp.mpf("0.5")),
        ("(4, 1) [max = 4, min < 4]", 4, 1, mp.mpf(4), mu2_s2),
        ("(4, 4) [both = 4]", 4, 4, mp.mpf(4), mu2_s2),
    ]
    for label, a0, b0, target, expected_ratio in test_pairs_s2:
        vals = {n: op_neg_n(s2, a0, b0, n) for n in [1, 5, 10, 20, 30, 31]}
        diff30 = vals[30] - target
        diff31 = vals[31] - target
        ratio_str = mp.nstr(diff31 / diff30, 10) if abs(diff30) > mp.mpf("1e-50") else "exact 0"
        print(f"  {label:28s}: n=1:{mp.nstr(vals[1],10)}, n=10:{mp.nstr(vals[10],10)}, "
              f"n=30:{mp.nstr(vals[30],12)}, ratio31/30={ratio_str}")
        if expected_ratio is not None:
            assert abs(diff31 / diff30 - expected_ratio) < mp.mpf("1e-4")

    # Above 4: max(a, b) > 4
    for label, a0, b0, ns in [
        ("(5, 1) [max=5 > 4]", mp.mpf(5), mp.mpf(1), [1, 2, 3, 4]),
        ("(4.1, 4.1) [max=4.1 > 4]", mp.mpf("4.1"), mp.mpf("4.1"), [1, 4, 8, 10, 11, 12]),
    ]:
        out = []
        for n in ns:
            v = op_neg_n(s2, a0, b0, n)
            out.append(f"n={n}:{mp.nstr(v, 14)}")
        print(f"  {label:28s}: " + ", ".join(out))
        assert abs(op_neg_n(s2, a0, b0, ns[-1]) - max(a0, b0)) < mp.mpf("1e-8")

    print("\n" + "=" * 72)
    print("PART III: GENERAL BASE c > 1, TRICHOTOMY, AND PHASE TRANSITION")
    print("=" * 72)
    print(f"  Euler threshold eta = e^(1/e) = {mp.nstr(eta, 20)}")
    print("  Summary table of 2[-1]_c 2 and image infimum log_c log_c 2:")
    for cname, c in [
        ("1.2", mp.mpf("1.2")),
        ("1.3", mp.mpf("1.3")),
        ("sqrt(2)", s2),
        ("1.43", mp.mpf("1.43")),
        ("e^(1/e)", eta),
        ("1.5", mp.mpf("1.5")),
        ("2", mp.mpf("2")),
        ("e", mp.e),
    ]:
        v22 = op_neg_n(c, 2, 2, 1)
        m1 = E_c_inv(c, E_c_inv(c, 2))
        if c < eta - mp.mpf("1e-12"):
            p1, p2 = fixed_points(c)
            extra = f"p1={mp.nstr(p1,8)}, 2p1={mp.nstr(2*p1,8)}, p2={mp.nstr(p2,8)}"
        elif abs(c - eta) < mp.mpf("1e-12"):
            extra = f"p=e={mp.nstr(mp.e,8)} (parabolic)"
        else:
            extra = "no real FP (floor=-inf)"
        print(f"    c={cname:8s}: 2[-1]_c 2 = {mp.nstr(v22,10):>12s}, im_inf = {mp.nstr(m1,10):>12s} | {extra}")

    # Verify Sub-regime III.1: c = 1.3 < sqrt(2) (2p1 < p2 -> approach from BELOW)
    c13 = mp.mpf("1.3")
    p1_13, p2_13 = fixed_points(c13)
    mu2_13 = 1 / (p2_13 * mp.log(c13))
    print(f"\n  Sub-regime III.1 (c = 1.3 < sqrt(2)): p1={mp.nstr(p1_13,12)}, 2p1={mp.nstr(2*p1_13,12)} < p2={mp.nstr(p2_13,12)}, mu2={mp.nstr(mu2_13,10)}")
    for a0, b0 in [(1, 1), (3, 3), (6, 2)]:
        v25 = op_neg_n(c13, a0, b0, 25)
        v26 = op_neg_n(c13, a0, b0, 26)
        err25 = v25 - p2_13
        err26 = v26 - p2_13
        print(f"    ({a0},{b0}) < p2: n=25 -> {mp.nstr(v25,14)}, err={mp.nstr(err25,6)} (BELOW!), ratio={mp.nstr(err26/err25,8)}")
        assert err25 < 0 and abs(err26 / err25 - mu2_13) < mp.mpf("1e-3")
    v_above = op_neg_n(c13, 10, 1, 6)
    print(f"    (10,1) [10 > p2]: n=6 -> {mp.nstr(v_above, 15)} (limit = 10)")
    assert abs(v_above - 10) < mp.mpf("1e-6")

    # Verify Sub-regime III.3: c = 1.43 in (sqrt(2), e^(1/e)) (2p1 > p2 -> approach from ABOVE!)
    c143 = mp.mpf("1.43")
    p1_143, p2_143 = fixed_points(c143)
    mu2_143 = 1 / (p2_143 * mp.log(c143))
    print(f"\n  Sub-regime III.3 (c = 1.43 in (sqrt(2), eta)): p1={mp.nstr(p1_143,12)}, 2p1={mp.nstr(2*p1_143,12)} > p2={mp.nstr(p2_143,12)}, mu2={mp.nstr(mu2_143,10)}")
    for a0, b0 in [(-5, -5), (1, 1), (2.5, 2.5)]:
        v60 = op_neg_n(c143, a0, b0, 60)
        v61 = op_neg_n(c143, a0, b0, 61)
        err60 = v60 - p2_143
        err61 = v61 - p2_143
        print(f"    ({a0},{b0}) < p2: n=60 -> {mp.nstr(v60,14)}, err={mp.nstr(err60,6)} (ABOVE!), ratio={mp.nstr(err61/err60,8)}")
        assert err60 > 0 and abs(err61 / err60 - mu2_143) < mp.mpf("5e-3")
    v_above143 = op_neg_n(c143, 5, 1, 8)
    print(f"    (5,1) [5 > p2]: n=8 -> {mp.nstr(v_above143, 15)} (limit = 5)")
    assert abs(v_above143 - 5) < mp.mpf("1e-10")

    # Verify Regime II: c = e^(1/e) (parabolic, O(1/n) convergence to e with coeff 2e!)
    print(f"\n  Regime II (parabolic c = e^(1/e)): fixed point e = {mp.nstr(mp.e, 12)}, 2e = {mp.nstr(2*mp.e, 10)}")
    for a0, b0 in [(-2, -2), (1, 2)]:
        vn = op_neg_n(eta, a0, b0, 400)
        scaled = 400 * (vn - mp.e)
        print(f"    ({a0},{b0}) <= e: n=400 -> {mp.nstr(vn,12)}, n*(val-e) = {mp.nstr(scaled, 8)} (asymp 2e={mp.nstr(2*mp.e, 8)})")
        assert vn > mp.e and abs(scaled - 2 * mp.e) < mp.mpf("0.2")
    v_eta_above = op_neg_n(eta, mp.mpf("3.5"), 1, 10)
    print(f"    (3.5, 1) [3.5 > e]: n=10 -> {mp.nstr(v_eta_above, 15)} (limit = 3.5)")
    assert abs(v_eta_above - mp.mpf("3.5")) < mp.mpf("1e-10")

    # Verify Regime I: c > e^(1/e) (limit is max(a,b) everywhere on R^2!)
    print("\n  Regime I (c > e^(1/e)): limit = max(a, b) on ALL of R^2:")
    for cname, c, nmax in [("1.5", mp.mpf("1.5"), 25), ("2", mp.mpf("2"), 8), ("e", mp.e, 6)]:
        for a0, b0 in [(-5, -2), (1, 2), (2, 2)]:
            vn = op_neg_n(c, a0, b0, nmax)
            err = vn - max(a0, b0)
            print(f"    c={cname:3s}, ({a0:2d},{b0:2d}), n={nmax:2d}: val={mp.nstr(vn, 16)}, val-max={mp.nstr(err, 6)}")
            assert err >= 0 and err < mp.mpf("1e-6")

    # Verify sl_2 conjugated Strip -1->0 (fixes (2,2;4) but breaks L_{-1})
    print("\n  sl_2 conjugated Strip -1->0 check:")

    def A_sl2(t, u, v):
        return (t * (1 + 3 * t) * u * v + (1 - t) * (1 + 3 * t) * (u + v) - 4 * t * (1 - t)) / ((1 + t) ** 2)

    t_val = mp.mpf("0.5")
    v22_sl2 = iter_E_inv(s2, A_sl2(t_val, iter_E(s2, 2, 2), iter_E(s2, 2, 2)), 2)
    assert abs(v22_sl2 - 4) < mp.mpf("1e-50")
    u_loc = mp.mpf("3")
    v_loc = u_loc / (u_loc - 1)
    aa_loc, bb_loc = iter_E_inv(s2, u_loc, 2), iter_E_inv(s2, v_loc, 2)
    v_loc_sl2 = iter_E_inv(s2, A_sl2(t_val, u_loc, v_loc), 2)
    v_loc_0 = op_neg_n(s2, aa_loc, bb_loc, 0)
    print(f"    sl_2 at (2,2), t=0.5: {mp.nstr(v22_sl2, 20)} (exact 4)")
    print(f"    sl_2 on L_-1 at u=3: A_sl2={mp.nstr(v_loc_sl2, 12)} vs a[0]b={mp.nstr(v_loc_0, 12)}, diff={mp.nstr(v_loc_sl2 - v_loc_0, 6)}")
    assert abs(v_loc_sl2 - v_loc_0) > mp.mpf("1e-3")

    print("\nALL ASSERTIONS PASSED!")


if __name__ == "__main__":
    main()
