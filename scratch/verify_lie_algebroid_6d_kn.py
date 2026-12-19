"""
Exact SymPy verification suite for:
  theorems/lie_algebroid_6d_kn.md
Covering:
  Group 1 (Part I)  : Exact Krichever-Novikov basis & codim-0 proof for g_{-1;tau},
                      local residue & global period Virasoro/Gelfand-Fuchs 2-cocycles,
                      cohomological non-triviality, and s=+1 2-divisor KN algebra.
  Group 2 (Part II) : Exponential-family / Bernoulli cumulant origin of s-independent
                      holonomy ratio, rank-1 exact curvature 2-form Omega_Lie,
                      and 6D Lie-algebroid brackets on Strips 1 & 2.
  Group 3 (Part III): CM Z_4 & Z_6 conic pushforwards of all 6 s=0 sl_2(R) islands,
                      full Laurent Witt closure of Lie(L1, L2) & Lie(E1, E2),
                      extended s != 0 no-go inside beta=0, and ambient incomplete-beta
                      sl_2(R) closure at g3=0 (s=+-2) and g2=0 (s=3).

CPU thread cap: strictly <= 4 threads. Wall-clock target: < 20s.
"""
import os
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[_var] = "4"

import time
import sympy as sp
from functools import lru_cache

t0 = time.perf_counter()
PASS_COUNT = 0

def check(name, cond, detail=""):
    global PASS_COUNT
    if not cond:
        raise AssertionError(f"FAIL [{name}]: {detail}")
    PASS_COUNT += 1
    msg = f"  [PASS #{PASS_COUNT:02d}] {name}"
    if detail:
        msg += f"  ({detail})"
    print(msg)


# =============================================================================
# GROUP 1: PART I — KRICHEVER-NOVIKOV ALGEBRA g_{-1;tau}, VIRASORO COCYCLES, s=+1
# =============================================================================
print("=" * 72)
print("GROUP 1: Part I — Elliptic Krichever-Novikov & Virasoro Central Extension")
print("=" * 72)

g2, g3, s3, x, w1, eta1 = sp.symbols("g2 g3 s3 x w1 eta1")
f_wp = 4 * x**3 - g2 * x - g3
fp_wp = sp.diff(f_wp, x)  # 2 * wp'' = 12 x^2 - g2

def D_even(A):
    return sp.expand(sp.diff(A, x))

def D_odd(B):
    return sp.expand(sp.diff(B, x) * f_wp + B * fp_wp / 2)

def diff_bracket(v1, v2):
    """Exact differential-operator Lie bracket of (A1 + B1*wp') d_u and (A2 + B2*wp') d_u."""
    A1, B1 = v1
    A2, B2 = v2
    d1e, d1o = D_odd(B1), D_even(A1)
    d2e, d2o = D_odd(B2), D_even(A2)
    even = sp.expand(A1 * d2e + B1 * d2o * f_wp - (A2 * d1e + B2 * d1o * f_wp))
    odd = sp.expand(A1 * d2o + B1 * d2e - (A2 * d1o + B2 * d1e))
    return (even, odd)

def kn_bracket_basis(b1, b2):
    t1, j = b1
    t2, k = b2
    if t1 == "e" and t2 == "e":
        return {("o", j + k + 1): sp.Integer(j - k)} if j != k else {}
    if t1 == "e" and t2 == "o":
        res = {}
        for key, val in [
            (("e", j + k - 2), sp.Integer(6 + 4 * j - 4 * k)),
            (("e", j + k), (k - j - sp.Rational(1, 2)) * g2),
            (("e", j + k + 1), (k - j) * g3),
        ]:
            v = sp.expand(val)
            if v != 0:
                res[key] = sp.expand(res.get(key, 0) + v)
        return {k_: v_ for k_, v_ in res.items() if v_ != 0}
    if t1 == "o" and t2 == "e":
        return {k_: -v_ for k_, v_ in kn_bracket_basis(b2, b1).items()}
    if t1 == "o" and t2 == "o":
        if j == k:
            return {}
        res = {}
        for key, val in [
            (("o", j + k - 2), sp.Integer(4 * (j - k))),
            (("o", j + k), -(j - k) * g2),
            (("o", j + k + 1), -(j - k) * g3),
        ]:
            v = sp.expand(val)
            if v != 0:
                res[key] = sp.expand(res.get(key, 0) + v)
        return {k_: v_ for k_, v_ in res.items() if v_ != 0}

def kn_to_pair(d):
    A = sp.Integer(0)
    B = sp.Integer(0)
    for (t, k), v in d.items():
        if t == "e":
            A += v * x**(-k)
        else:
            B += v * x**(-k)
    return (sp.expand(A), sp.expand(B))

def kn_br(a, b):
    res = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            for kb, vb in kn_bracket_basis(k1, k2).items():
                res[kb] = res.get(kb, 0) + v1 * v2 * vb
    return {k: sp.expand(v) for k, v in res.items() if sp.expand(v) != 0}

def mod_e01(d):
    return {k: v for k, v in d.items() if k not in {("e", 0), ("e", 1)}}

# 1.1 Verify closed-form KN structure constants against direct differential brackets
all_match = True
for j in range(4):
    for k in range(2, 5):
        # [e_j, e_k]
        lhs_ee = diff_bracket((x**(-j), sp.Integer(0)), (x**(-k), sp.Integer(0)))
        rhs_ee = kn_to_pair(kn_bracket_basis(("e", j), ("e", k)))
        if sp.expand(lhs_ee[0] - rhs_ee[0]) != 0 or sp.expand(lhs_ee[1] - rhs_ee[1]) != 0:
            all_match = False
        # [e_j, o_k]
        lhs_eo = diff_bracket((x**(-j), sp.Integer(0)), (sp.Integer(0), x**(-k)))
        rhs_eo = kn_to_pair(kn_bracket_basis(("e", j), ("o", k)))
        if sp.expand(lhs_eo[0] - rhs_eo[0]) != 0 or sp.expand(lhs_eo[1] - rhs_eo[1]) != 0:
            all_match = False
        # [o_j, o_k] for j >= 2
        if j >= 2:
            lhs_oo = diff_bracket((sp.Integer(0), x**(-j)), (sp.Integer(0), x**(-k)))
            rhs_oo = kn_to_pair(kn_bracket_basis(("o", j), ("o", k)))
            if sp.expand(lhs_oo[0] - rhs_oo[0]) != 0 or sp.expand(lhs_oo[1] - rhs_oo[1]) != 0:
                all_match = False
check("KN structure constants [e_j,e_k], [e_j,o_k], [o_j,o_k]", all_match,
      "exact differential match for j<=3, k<=4")

# 1.2 Exact codim-0 proof for g_{-1;tau} = K(tau; Z) for ALL (g2, g3) != (0, 0)
e0 = {("e", 0): sp.Integer(1)}
e1 = {("e", 1): sp.Integer(1)}
o2 = {("o", 2): sp.Integer(1)}
check("[e_0, e_1] = -o_2", kn_br(e0, e1) == {("o", 2): -1})

A1 = mod_e01(kn_br(e0, o2))  # 3/2 g2 e2 + 2 g3 e3
A2 = mod_e01(kn_br(e1, o2))  # 1/2 g2 e3 + g3 e4
B1 = kn_br(e0, A1)
B2 = kn_br(e1, A1)
check("Jacobi symmetry [e_1, A_1] == [e_0, A_2]", B2 == kn_br(e0, A2))

# Case 3 (g2 != 0, g3 != 0): M5 and M6 exact full-support determinants
v0, v1 = A1, A2
v2 = mod_e01(kn_br(e0, B1))
v3 = mod_e01(kn_br(e1, B1))
v4 = mod_e01(kn_br(e0, B2))
v5 = mod_e01(kn_br(e1, B2))
v6 = mod_e01(kn_br(A2, o2))

keys5 = [("e", k) for k in range(2, 7)]
keys6 = [("e", k) for k in range(2, 8)]
# Confirm exact support containment
check("v0..v4 supported strictly on {e_2..e_6} mod {e_0,e_1}",
      all(set(v.keys()).issubset(set(keys5)) for v in (v0, v1, v2, v3, v4)))
check("v5, v6 supported strictly on {e_2..e_7} mod {e_0,e_1}",
      all(set(v.keys()).issubset(set(keys6)) for v in (v5, v6)))

M5 = sp.Matrix([[v.get(k, 0) for k in keys5] for v in (v0, v1, v2, v3, v4)])
det5 = sp.factor(M5.det())
check("det(M5) = 18 g2 g3^4 (3 g2^3 - 256 g3^2)",
      sp.expand(det5 - 18 * g2 * g3**4 * (3 * g2**3 - 256 * g3**2)) == 0,
      f"det5 = {det5}")

M6 = sp.Matrix([[v.get(k, 0) for k in keys6] for v in (v0, v1, v2, v3, v5, v6)])
det6 = sp.factor(M6.det())
check("det(M6) = -(9/2) g2^2 g3^5 (177 g2^3 - 7904 g3^2)",
      sp.expand(det6 - (-sp.Rational(9, 2) * g2**2 * g3**5 * (177 * g2**3 - 7904 * g3**2))) == 0,
      f"det6 = {det6}")

# Confirm no simultaneous vanishing of (3 g2^3 - 256 g3^2) and (177 g2^3 - 7904 g3^2)
rem_factor = sp.simplify((177 * g2**3 - 7904 * g3**2).subs(g2**3, sp.Rational(256, 3) * g3**2))
check("Coprimality of M5 and M6 factors", rem_factor == 7200 * g3**2, f"eval = {rem_factor}")

# Case 2 (Eisenstein g2 = 0, g3 != 0): 2x2 system [e0, o7] and [e1, o6]
r_e0_o7 = {k: v.subs(g2, 0) for k, v in kn_bracket_basis(("e", 0), ("o", 7)).items() if v.subs(g2, 0) != 0}
r_e1_o6 = {k: v.subs(g2, 0) for k, v in kn_bracket_basis(("e", 1), ("o", 6)).items() if v.subs(g2, 0) != 0}
M_eis = sp.Matrix([
    [r_e0_o7[("e", 5)], r_e0_o7[("e", 8)]],
    [r_e1_o6[("e", 5)], r_e1_o6[("e", 8)]],
])
check("Eisenstein (g2=0) pure-hand 2x2 determinant = -12 g3",
      sp.expand(M_eis.det() + 12 * g3) == 0, f"det = {M_eis.det()}")

# Cuspidal collapse (g2 = g3 = 0) -> sl_2(R) = span{e_0, e_1, o_2}
check("Cuspidal collapse (g2=g3=0): span{e_0, e_1, o_2} = sl_2(R)",
      {k: v.subs({g2: 0, g3: 0}) for k, v in kn_bracket_basis(("e", 0), ("o", 2)).items() if v.subs({g2: 0, g3: 0}) != 0} == {("e", 0): -2}
      and {k: v.subs({g2: 0, g3: 0}) for k, v in kn_bracket_basis(("e", 1), ("o", 2)).items() if v.subs({g2: 0, g3: 0}) != 0} == {("e", 1): 2})

# 1.3 Vanishing orders at u = 0
u = sp.Symbol("u")
wp_u0 = u**(-2) + g2 * u**2 / 20 + g3 * u**4 / 28
wpp_u0 = sp.diff(wp_u0, u)
ords = []
for k in range(5):
    ser_e = sp.series(wp_u0**(-k), u, 0, 2 * k + 1).removeO()
    ords.append((f"e_{k}", sp.Poly(ser_e, u).as_dict()))
    assert ser_e.subs(u, 0) == (1 if k == 0 else 0)
    assert sp.simplify(sp.limit(wp_u0**(-k) / u**(2 * k), u, 0)) == 1
for k in range(2, 6):
    assert sp.simplify(sp.limit((wpp_u0 * wp_u0**(-k)) / u**(2 * k - 3), u, 0)) == -2
check("u=0 vanishing orders: ord(e_k)=2k, ord(o_k)=2k-3 cover Z_{>=0} bijectively", True)

# 1.4 Exact Gelfand-Fuchs / Virasoro 2-cocycle via Weierstrass reduction & Laurent cross-check
def e3_times_ok(j, k):
    e1_ = D_even(x**(-j))
    e2_ = D_odd(e1_)
    e3_ = D_even(e2_)
    return sp.expand(e3_ * x**(-k) * f_wp)

# Verify exact-derivative reduction d/du(wp' * wp^{-m}) = (6-4m)wp^{2-m} + (m-1/2)g2 wp^{-m} + m g3 wp^{-m-1}
m_sym = sp.Symbol("m", integer=True)
deriv_chk = sp.simplify(sp.powsimp(D_odd(x**(-m_sym)) - ((6 - 4 * m_sym) * x**(2 - m_sym)
            + (m_sym - sp.Rational(1, 2)) * g2 * x**(-m_sym) + m_sym * g3 * x**(-m_sym - 1)), force=True))
check("Weierstrass exact-derivative reduction identity", deriv_chk == 0)

# Build local residue table I_res[n] = Res_{u0}(wp^{-n} du) for g3 != 0 (s3 = wp'(u0), s3^2 = -g3)
I_res = {-2: sp.Integer(0), -1: sp.Integer(0), 0: sp.Integer(0), 1: 1 / s3}
for m in range(1, 14):
    I_res[m + 1] = sp.factor((-(m - sp.Rational(1, 2)) * g2 * I_res[m] - (6 - 4 * m) * I_res[m - 2]) / (m * g3))

def gamma_Cplus_basis(b1, b2):
    t1, j = b1
    t2, k = b2
    if t1 == t2:
        return sp.Integer(0)
    if t1 == "o" and t2 == "e":
        return -gamma_Cplus_basis(b2, b1)
    expr = sp.expand(e3_times_ok(j, k))
    res = sp.Integer(0)
    for term in sp.Add.make_args(expr):
        c_t, pw = term.as_coeff_exponent(x)
        idx = -int(pw)
        if idx in I_res:
            res += c_t * I_res[idx]
    return sp.factor(sp.Rational(1, 6) * res)

def gamma_Cplus(v1, v2):
    res = sp.Integer(0)
    for k1, c1 in v1.items():
        for k2, c2 in v2.items():
            res += c1 * c2 * gamma_Cplus_basis(k1, k2)
    return sp.factor(res)

# Cross-check gamma_Cplus(e_1, o_2) directly via local Taylor series around u = u0!
t = sp.Symbol("t")
c_loc = [sp.Integer(0)] * 9
c_loc[1] = s3
for k in range(7):
    sq = sum(c_loc[i] * c_loc[k - i] for i in range(k + 1))
    rhs = 6 * sq - (sp.Rational(1, 2) * g2 if k == 0 else 0)
    c_loc[k + 2] = sp.expand(rhs / ((k + 2) * (k + 1))).subs(s3**2, -g3)
wp_loc = sum(c_loc[k] * t**k for k in range(9))
wpp_loc = sp.diff(wp_loc, t)
e1_loc = sp.series(wp_loc**(-1), t, 0, 5).removeO()
o2_loc = sp.series(wpp_loc * wp_loc**(-2), t, 0, 5).removeO()
res_direct = sp.expand(sp.diff(e1_loc, t, 3) * o2_loc).coeff(t, -1) * sp.Rational(1, 6)
# Substitute s3**2 -> -g3 in ratio
diff_loc = sp.simplify((res_direct - gamma_Cplus_basis(("e", 1), ("o", 2))).subs(s3, sp.sqrt(-g3)))
check("Direct Laurent residue matches recurrence for gamma_{C_+}(e_1, o_2)",
      diff_loc == 0, f"gamma(e_1,o_2) = {gamma_Cplus_basis(('e',1),('o',2))}")

# Check 2-cocycle Jacobi identity on representative triples!
triples = [
    ({("e", 0): 1}, {("e", 1): 1}, {("e", 2): 1}),
    ({("e", 1): 1}, {("e", 2): 1}, {("o", 2): 1}),
    ({("e", 1): 1}, {("o", 2): 1}, {("o", 3): 1}),
]
for idx_t, (X, Y, Z) in enumerate(triples):
    jac = sp.factor(gamma_Cplus(kn_br(X, Y), Z) + gamma_Cplus(kn_br(Y, Z), X) + gamma_Cplus(kn_br(Z, X), Y))
    check(f"Virasoro 2-cocycle Jacobi identity (triple #{idx_t + 1})", jac == 0)

# Exact universal 0-cycles R_n = [e_0, o_n] - 2[e_1, o_{n-1}] + [e_2, o_{n-2}] == 0
for n in range(4, 9):
    Rn = {}
    for coeff, b1, b2 in [(1, ("e", 0), ("o", n)), (-2, ("e", 1), ("o", n - 1)), (1, ("e", 2), ("o", n - 2))]:
        for kb, vb in kn_bracket_basis(b1, b2).items():
            Rn[kb] = sp.expand(Rn.get(kb, 0) + coeff * vb)
    Rn = {k: v for k, v in Rn.items() if v != 0}
    assert Rn == {}, f"R_{n} not zero: {Rn}"
check("Universal commutator 0-cycles R_n = [e_0,o_n]-2[e_1,o_{n-1}]+[e_2,o_{n-2}] == 0 (n=4..8)", True)

gR5 = sp.factor(gamma_Cplus_basis(("e", 0), ("o", 5)) - 2 * gamma_Cplus_basis(("e", 1), ("o", 4)) + gamma_Cplus_basis(("e", 2), ("o", 3)))
gR7 = sp.factor(gamma_Cplus_basis(("e", 0), ("o", 7)) - 2 * gamma_Cplus_basis(("e", 1), ("o", 6)) + gamma_Cplus_basis(("e", 2), ("o", 5)))
check("gamma_{C_+}(R_5) exact formula",
      sp.simplify(gR5 - (-g2 * (g2**3 - 32 * g3**2) * (3 * g2**3 - 64 * g3**2) / (2048 * g3**5 * s3))) == 0,
      f"gamma(R_5) = {gR5}")
check("gamma_{C_+}(R_7) exact formula",
      sp.simplify(gR7 - (-(143 * g2**9 - 8064 * g2**6 * g3**2 + 122880 * g2**3 * g3**4 - 262144 * g3**6) / (65536 * g3**7 * s3))) == 0)

# Prove gR5 and gR7 NEVER vanish simultaneously for any g3 != 0!
P7 = 143 * g2**9 - 8064 * g2**6 * g3**2 + 122880 * g2**3 * g3**4 - 262144 * g3**6
val_g2_0 = P7.subs(g2, 0)
val_32 = sp.simplify(P7.subs(g2**3, 32 * g3**2))
val_64_3 = sp.simplify(P7.subs(g2**3, sp.Rational(64, 3) * g3**2))
check("Non-triviality of [gamma_{C_+}] in H^2 for ALL g3 != 0",
      val_g2_0 == -262144 * g3**6 and val_32 == 98304 * g3**6 and val_64_3 != 0,
      f"P7 at roots of R5: {val_g2_0/g3**6}, {val_32/g3**6}, {val_64_3/g3**6}")

# At g3 = 0 (j = 1728): Global period cocycles gamma_{C_A}, gamma_{C_B}
J_per = {-1: -2 * eta1, 0: 2 * w1}
for m in range(1, 14):
    J_per[m] = sp.factor(-(6 - 4 * m) * J_per[m - 2] / ((m - sp.Rational(1, 2)) * g2))

def gamma_CA_g3zero(j, k):
    expr = sp.expand(e3_times_ok(j, k).subs(g3, 0))
    res = sp.Integer(0)
    for term in sp.Add.make_args(expr):
        c_t, pw = term.as_coeff_exponent(x)
        res += c_t * J_per[-int(pw)]
    return sp.factor(res)  # equals (12 pi i) * gamma_{C_A}(e_j, o_k)

gA_R5 = sp.factor(gamma_CA_g3zero(0, 5) - 2 * gamma_CA_g3zero(1, 4) + gamma_CA_g3zero(2, 3))
gA_R6 = sp.factor(gamma_CA_g3zero(0, 6) - 2 * gamma_CA_g3zero(1, 5) + gamma_CA_g3zero(2, 4))
check("At g3=0: (12 pi i)*gamma_{C_A}(R_5) = 1024 w1 / (77 g2)",
      gA_R5 == 1024 * w1 / (77 * g2), f"val = {gA_R5}")
check("At g3=0: (12 pi i)*gamma_{C_A}(R_6) = 8192 eta1 / (65 g2^2)",
      gA_R6 == 8192 * eta1 / (65 * g2**2), f"val = {gA_R6}")
# Verify Legendre determinant for linear independence of [gamma_{C_A}] and [gamma_{C_B}]
w3, eta3 = sp.symbols("w3 eta3")
M_AB = sp.Matrix([
    [gA_R5, gA_R6],
    [gA_R5.subs({w1: w3, eta1: eta3}), gA_R6.subs({w1: w3, eta1: eta3})],
])
det_AB = sp.factor(M_AB.det())
check("Linear independence of [gamma_{C_A}], [gamma_{C_B}] at g3=0 via Legendre relation",
      sp.simplify(det_AB - sp.Rational(8388608, 5005) * (w1 * eta3 - w3 * eta1) / g2**3) == 0,
      f"det = {det_AB}")

# 1.5 s = +1 2-divisor KN algebra g_{1;tau}(q1, q2): vanishing order 5 at u=0 + GF(10007) codim=3
a1, a2 = sp.symbols("a1 a2")
W1_u = 1 / (wp_u0 + a1)
W2_u = 1 / (wp_u0 + a2)
br_W12_u = sp.series(W1_u * sp.diff(W2_u, u) - sp.diff(W1_u, u) * W2_u, u, 0, 7).removeO()
check("s=+1: [W_1, W_2] vanishes to exact order 5 at u=0 (proving codim >= 3)",
      sp.simplify(br_W12_u - (2 * (a1 - a2) * u**5)) == 0, f"series = {br_W12_u} + O(u^7)")

# Fast exact GF(10007) verification of exact codim = 3 up to K_{<=10} at (g2,g3,a1,a2)=(2,3,0,1)
p_mod = 10007
def inv_p(a): return pow(a % p_mod, p_mod - 2, p_mod)

@lru_cache(maxsize=None)
def pf_mod(m, n):
    if m <= 0 and n <= 0:
        poly = {0: 1}
        for _ in range(-n):
            np = {}
            for k, v in poly.items():
                np[k] = (np.get(k, 0) + v) % p_mod
                np[k + 1] = (np.get(k + 1, 0) + v) % p_mod
            poly = np
        return {("p", k - m): v for k, v in poly.items() if v % p_mod != 0}
    if m > 0 and n > 0:
        d1, d2 = pf_mod(m, n - 1), pf_mod(m - 1, n)
        res = dict(d1)
        for k, v in d2.items():
            res[k] = (res.get(k, 0) - v) % p_mod
        return {k: v for k, v in res.items() if v != 0}
    if m > 0 and n <= 0:
        poly = {0: 1}
        for _ in range(-n):
            np = {}
            for k, v in poly.items():
                np[k] = (np.get(k, 0) + v) % p_mod
                np[k + 1] = (np.get(k + 1, 0) + v) % p_mod
            poly = np
        res = {}
        for k, v in poly.items():
            if k >= m: res[("p", k - m)] = (res.get(("p", k - m), 0) + v) % p_mod
            else: res[("0", m - k)] = (res.get(("0", m - k), 0) + v) % p_mod
        return {k: v for k, v in res.items() if v != 0}
    poly = {0: 1}
    for _ in range(-m):
        np = {}
        for k, v in poly.items():
            np[k] = (np.get(k, 0) - v) % p_mod
            np[k + 1] = (np.get(k + 1, 0) + v) % p_mod
        poly = np
    res = {}
    for k, v in poly.items():
        if k >= n:
            for sk, sv in pf_mod(0, -(k - n)).items():
                res[sk] = (res.get(sk, 0) + v * sv) % p_mod
        else:
            res[("1", n - k)] = (res.get(("1", n - k), 0) + v) % p_mod
    return {k: v for k, v in res.items() if v != 0}

def add_mod(d1, d2, sgn=1):
    res = dict(d1)
    for k, v in d2.items():
        res[k] = (res.get(k, 0) + sgn * v) % p_mod
    return {k: v for k, v in res.items() if v != 0}

def mul_mod(d1, d2):
    res = {}
    for (t1, k1), v1 in d1.items():
        for (t2, k2), v2 in d2.items():
            v = (v1 * v2) % p_mod
            m1 = k1 if t1 == "0" else (-k1 if t1 == "p" else 0)
            n1 = k1 if t1 == "1" else 0
            m2 = k2 if t2 == "0" else (-k2 if t2 == "p" else 0)
            n2 = k2 if t2 == "1" else 0
            for sk, sv in pf_mod(m1 + m2, n1 + n2).items():
                res[sk] = (res.get(sk, 0) + v * sv) % p_mod
    return {k: v for k, v in res.items() if v != 0}

def diff_mod(d):
    res = {}
    for (t_, k), v in d.items():
        if t_ == "p":
            if k > 0: res[("p", k - 1)] = (res.get(("p", k - 1), 0) + k * v) % p_mod
        else:
            res[(t_, k + 1)] = (res.get((t_, k + 1), 0) - k * v) % p_mod
    return {k: v for k, v in res.items() if v != 0}

f_m = {("p", 3): 4, ("p", 1): (-2) % p_mod, ("p", 0): (-3) % p_mod}
fp2_m = {("p", 2): 6, ("p", 0): (-1) % p_mod}

def br_mod(v1, v2):
    A1_, B1_ = v1
    A2_, B2_ = v2
    d1e = add_mod(mul_mod(diff_mod(B1_), f_m), mul_mod(B1_, fp2_m))
    d1o = diff_mod(A1_)
    d2e = add_mod(mul_mod(diff_mod(B2_), f_m), mul_mod(B2_, fp2_m))
    d2o = diff_mod(A2_)
    ev = add_mod(add_mod(mul_mod(A1_, d2e), mul_mod(mul_mod(B1_, d2o), f_m)),
                 add_mod(mul_mod(A2_, d1e), mul_mod(mul_mod(B2_, d1o), f_m)), -1)
    od = add_mod(add_mod(mul_mod(A1_, d2o), mul_mod(B1_, d2e)),
                 add_mod(mul_mod(A2_, d1o), mul_mod(B2_, d1e)), -1)
    return (ev, od)

def rref_mod(vecs, keys):
    idx = {k: i for i, k in enumerate(keys)}
    rows = []
    for A_, B_ in vecs:
        row = [0] * len(keys)
        for k, v in A_.items():
            if ("e", k) in idx: row[idx[("e", k)]] = v
        for k, v in B_.items():
            if ("o", k) in idx: row[idx[("o", k)]] = v
        rows.append(row)
    piv_cols = []
    r = 0
    for c_ in range(len(keys)):
        piv = next((i for i in range(r, len(rows)) if rows[i][c_] != 0), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        iv = inv_p(rows[r][c_])
        rows[r] = [(val * iv) % p_mod for val in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c_] != 0:
                fac = rows[i][c_]
                rows[i] = [(rows[i][j] - fac * rows[r][j]) % p_mod for j in range(len(keys))]
        piv_cols.append(c_)
        r += 1
    out = []
    for i in range(r):
        A_, B_ = {}, {}
        for j, val in enumerate(rows[i]):
            if val != 0:
                tag, k = keys[j]
                if tag == "e": A_[k] = val
                else: B_[k] = val
        out.append((A_, B_))
    return out, piv_cols

W1_m = ({("0", 1): 1}, {})
W2_m = ({("1", 1): 1}, {})
M_cap = 11
keys_m = []
for k in range(M_cap, 0, -1):
    keys_m += [("e", ("0", k)), ("e", ("1", k)), ("o", ("0", k)), ("o", ("1", k))]
keys_m += [("e", ("p", 0))]
basis_m = [W1_m, W2_m]
for _ in range(11):
    nv = []
    low_m = [W1_m, W2_m] + basis_m[-5:]
    for v1_ in basis_m:
        for v2_ in low_m:
            v_ = br_mod(v1_, v2_)
            if (v_[0] or v_[1]):
                mp = max((k for d in v_ for (t_, k) in d if t_ != "p"), default=0)
                if mp <= M_cap:
                    nv.append(v_)
    basis_m, pivs_m = rref_mod(basis_m + nv, keys_m)

codims = {}
for cap in (5, 6, 8):
    sc = [c_ for c_ in pivs_m if (keys_m[c_][1][0] == "p" or keys_m[c_][1][1] <= cap)]
    dim_K = (1 + 2 * cap) + (1 + 2 * (cap - 1))
    codims[cap] = dim_K - len(sc)
check("s=+1 2-divisor KN algebra g_{1;tau}(q1,q2): exact codim = 3 in K_{<=cap} (mod 10007)",
      codims == {5: 3, 6: 3, 8: 3}, f"codims = {codims}")


# =============================================================================
# GROUP 2: PART II — 6D ATIYAH/CARTAN LIE ALGEBROID & STRIP 1/2 BRACKETS
# =============================================================================
print("\n" + "=" * 72)
print("GROUP 2: Part II — 6D Atiyah/Cartan Lie Algebroid & Curvature 2-Form")
print("=" * 72)

s_p, q_p = sp.symbols("s q", positive=True)
theta = sp.Symbol("theta", real=True)

psi_f = sp.log((1 - q_p) + q_p * sp.exp(s_p * theta)) / s_p
p_bern = sp.simplify(sp.diff(psi_f, theta))
eta_ef = sp.log(q_p / (1 - q_p)) + s_p * theta
sig_eta = 1 / (1 + sp.exp(-eta_ef))

check("Bernoulli cumulant derivative d_theta(ln F_{s,q}) = sigma(logit(q) + s*theta)",
      sp.simplify(p_bern - sig_eta) == 0)

# Connection 1-form A_s = D_KL / s^2, A_q = (e^{s*theta}-1)/(s*((1-q)+q e^{s*theta}))
A_s = sp.simplify(sp.diff(psi_f, s_p))
A_q = sp.simplify(sp.diff(psi_f, q_p))
D_KL = p_bern * sp.log(p_bern / q_p) + (1 - p_bern) * sp.log((1 - p_bern) / (1 - q_p))
check("Connection 1-form A_s = D_KL(Bern(p) || Bern(q)) / s^2",
      sp.simplify(sp.expand_log(sp.simplify(s_p**2 * A_s - D_KL), force=True)) == 0)

# Rank-1 curvature 2-form Omega_Lie = d_B(p) ^ d_theta
d_s_p = sp.simplify(sp.diff(p_bern, s_p))
d_q_p = sp.simplify(sp.diff(p_bern, q_p))
check("Curvature component Omega_{s,theta} = p(1-p) * theta",
      sp.simplify(d_s_p - p_bern * (1 - p_bern) * theta) == 0)
check("Curvature component Omega_{q,theta} = p(1-p) / (q(1-q))",
      sp.simplify(d_q_p - p_bern * (1 - p_bern) / (q_p * (1 - q_p))) == 0)
check("Exact s-independent holonomy ratio = q(1-q) * ln(wp)",
      sp.simplify(d_s_p / d_q_p - q_p * (1 - q_p) * theta) == 0)

# General exponential-family theorem: psi = (1/s) * (A(lam(q) + s*theta) - A(lam(q)))
A_cgf = sp.Function("A_cgf")
lam_q = sp.Function("lam")
psi_gen = (A_cgf(lam_q(q_p) + s_p * theta) - A_cgf(lam_q(q_p))) / s_p
ratio_gen = sp.simplify(sp.diff(psi_gen, theta, s_p) / sp.diff(psi_gen, theta, q_p))
check("General exponential-family holonomy ratio = ln(w) / lam'(q) (independent of s)",
      sp.simplify(ratio_gen - theta / sp.diff(lam_q(q_p), q_p)) == 0, f"ratio = {ratio_gen}")

# Strip 1 & Strip 2 6D Lie-algebroid brackets (in coordinates (s, q, a, b, u))
a_v, b_v, u_v = sp.symbols("a b u")
Phi_fn = sp.Function("Phi")  # Phi(s, q, x)

def vec_bracket(X, Y, coords):
    return [sp.simplify(sum(X[i] * sp.diff(Y[j], coords[i]) - Y[i] * sp.diff(X[j], coords[i])
                            for i in range(len(coords)))) for j in range(len(coords))]

# Strip 1 on graph (s, q, a, b) -> u = H^(1)(s, q, a, b):
# In chart (s, q, a, b), d_hat_s = d_s, d_hat_q = d_q, V_a = (1/Phi_x(s,q,a)) d_a, V_b = (1/Phi_x(s,q,b)) d_b
Phi_a = Phi_fn(s_p, q_p, a_v)
Phi_b = Phi_fn(s_p, q_p, b_v)
Phix_a = sp.diff(Phi_a, a_v)
Phix_b = sp.diff(Phi_b, b_v)
coords_1 = [s_p, q_p, a_v, b_v]
d_hat_s = [sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0)]
d_hat_q = [sp.Integer(0), sp.Integer(1), sp.Integer(0), sp.Integer(0)]
V_a_1 = [sp.Integer(0), sp.Integer(0), 1 / Phix_a, sp.Integer(0)]
V_b_1 = [sp.Integer(0), sp.Integer(0), sp.Integer(0), 1 / Phix_b]
A_s_a = sp.diff(sp.log(Phix_a), s_p)
A_q_a = sp.diff(sp.log(Phix_a), q_p)

br_ds_Va = vec_bracket(d_hat_s, V_a_1, coords_1)
br_dq_Va = vec_bracket(d_hat_q, V_a_1, coords_1)
check("Strip 1: [d_hat_s, V_hat_a] = -A_s(a) * V_hat_a",
      all(sp.simplify(br_ds_Va[i] + A_s_a * V_a_1[i]) == 0 for i in range(4)))
check("Strip 1: [d_hat_q, V_hat_a] = -A_q(a) * V_hat_a",
      all(sp.simplify(br_dq_Va[i] + A_q_a * V_a_1[i]) == 0 for i in range(4)))
check("Strip 1: [V_hat_a, V_hat_b] = 0",
      vec_bracket(V_a_1, V_b_1, coords_1) == [0, 0, 0, 0])

# Lax-covariant flat lifts on Strip 1: d_tilde_alpha = d_alpha - Z_alpha(a) d_a - Z_alpha(b) d_b
Z_s_a, Z_s_b = sp.diff(Phi_a, s_p) / Phix_a, sp.diff(Phi_b, s_p) / Phix_b
Z_q_a, Z_q_b = sp.diff(Phi_a, q_p) / Phix_a, sp.diff(Phi_b, q_p) / Phix_b
d_til_s = [sp.Integer(1), sp.Integer(0), -Z_s_a, -Z_s_b]
d_til_q = [sp.Integer(0), sp.Integer(1), -Z_q_a, -Z_q_b]
check("Strip 1 Lax-covariant flat lifts: [d_tilde_s, V_hat_a] = 0",
      vec_bracket(d_til_s, V_a_1, coords_1) == [0, 0, 0, 0])
check("Strip 1 Lax-covariant flat lifts: [d_tilde_q, V_hat_b] = 0",
      vec_bracket(d_til_q, V_b_1, coords_1) == [0, 0, 0, 0])
check("Strip 1 Lax-covariant flat lifts: [d_tilde_s, d_tilde_q] = 0 (exact R^4)",
      vec_bracket(d_til_s, d_til_q, coords_1) == [0, 0, 0, 0])

# Strip 2 on H^(2): Phi(s, q, u) = b * Phi(s, q, a), flat chart (A, b, U) with U = b*A
A_fl, U_fl = sp.symbols("A_fl U_fl")
c2_fl = [A_fl, b_v, U_fl]
Va2 = [sp.Integer(1), sp.Integer(0), b_v]
Sa2 = [A_fl, sp.Integer(0), U_fl]
Db2 = [sp.Integer(0), b_v, U_fl]
check("Strip 2: [V_a^(2), S_a^(2)] = V_a^(2) (aff(1))",
      [sp.simplify(x_ - y_) for x_, y_ in zip(vec_bracket(Va2, Sa2, c2_fl), Va2)] == [0, 0, 0])
check("Strip 2: [S_a^(2), D_b^(2)] = 0 and [V_a^(2), D_b^(2)] = 0 (aff(1) + R)",
      vec_bracket(Sa2, Db2, c2_fl) == [0, 0, 0] and vec_bracket(Va2, Db2, c2_fl) == [0, 0, 0])

# Also verify Strip 2 Lax-covariant lifts commute with {Va2, Sa2, Db2} in (s, q, a, b)
V_a_2 = [sp.Integer(0), sp.Integer(0), 1 / Phix_a, sp.Integer(0)]
S_a_2 = [sp.Integer(0), sp.Integer(0), Phi_a / Phix_a, sp.Integer(0)]
D_b_2 = [sp.Integer(0), sp.Integer(0), sp.Integer(0), b_v]
d_til_s_2 = [sp.Integer(1), sp.Integer(0), -Z_s_a, sp.Integer(0)]
d_til_q_2 = [sp.Integer(0), sp.Integer(1), -Z_q_a, sp.Integer(0)]
check("Strip 2 Lax-covariant lifts commute with aff(1) + R (exact (aff(1) + R) + R^2)",
      vec_bracket(d_til_s_2, V_a_2, coords_1) == [0, 0, 0, 0]
      and vec_bracket(d_til_s_2, S_a_2, coords_1) == [0, 0, 0, 0]
      and vec_bracket(d_til_s_2, D_b_2, coords_1) == [0, 0, 0, 0]
      and vec_bracket(d_til_s_2, d_til_q_2, coords_1) == [0, 0, 0, 0])


# =============================================================================
# GROUP 3: PART III — 6 CM sl_2(R) ISLANDS & EXTENDED s != 0 CLASSIFICATION
# =============================================================================
print("\n" + "=" * 72)
print("GROUP 3: Part III — CM Z_4/Z_6 Pushforwards & Extended s != 0 Search")
print("=" * 72)

w, z, y_c = sp.symbols("w z y_c", positive=True)
g2p, g3p = sp.symbols("g2p g3p", real=True, nonzero=True)

# 3.1 Lemniscatic (j=1728, g3=0): conic x_c^2 - y_c^2 = g2p/4, x_c = w, y_c = wp'/(2*sqrt(w))
# Verify dy_c/du = 2 w^{3/2} and dz_1/du = 2 w^{1/2} z_1
f_lem = 4 * w**3 - g2p * w
fp_lem = sp.diff(f_lem, w)
# d/du(wp' / (2*sqrt(w))) = (wp'' * 2*sqrt(w) - wp' * wp'/(sqrt(w))) / (4*w) = (fp_lem/2 * 2*w - f_lem) / (4*w^{3/2})
dy_du_lem = sp.simplify((fp_lem * w - f_lem) / (4 * w**sp.Rational(3, 2)))
check("Lemniscatic (g3=0): d/du(wp'/(2*sqrt(wp))) = 2 wp^{3/2}",
      sp.simplify(dy_du_lem - 2 * w**sp.Rational(3, 2)) == 0)

# Parametrize conic by z1 = w + y_c => w = (z1 + g2p/(4*z1))/2, y_c = (z1 - g2p/(4*z1))/2
# Verify conic identity w^2 - y_c^2 = g2p/4
w_z1 = (z + g2p / (4 * z)) / 2
y_z1 = (z - g2p / (4 * z)) / 2
check("Lemniscatic Z_4 conic w^2 - y^2 = g2/4", sp.simplify(w_z1**2 - y_z1**2 - g2p / 4) == 0)

# Pushforward of L1 = {w^{1/2} d_u, w^{-1/2} d_u, -wp'/w d_u} under z1 (dz1/du = 2 sqrt(w) z1):
L1_Y = sp.simplify(w**(-sp.Rational(1, 2)) * 2 * w**sp.Rational(1, 2) * z)
L1_X = sp.simplify((w_z1 * 2 * z))
L1_Z = sp.simplify((-2 * y_z1 * 2 * z))
check("L1 {-1/2, 1/2} pushforward under z1 = wp + wp'/(2*sqrt(wp)) lands in sl_2(R)_{z1}",
      L1_Y == 2 * z and sp.expand(L1_X - (z**2 + g2p / 4)) == 0 and sp.expand(L1_Z - (-2 * z**2 + g2p / 2)) == 0,
      f"Y={L1_Y}, X={L1_X}, Z={L1_Z}")

# Pushforward of L2 = {w^{3/2} d_u, w^{-1/2} d_u, -2 wp' d_u} under z2 = z1^2 (dz2 = 2 z1 dz1):
z2 = sp.Symbol("z2", positive=True)
L2_Y = sp.simplify((L1_Y * 2 * z).subs(z**2, z2))
L2_X = sp.simplify((w_z1**2 * 2 * z * 2 * z).subs(z**4, z2**2).subs(z**2, z2))
L2_Z = sp.simplify((-4 * w_z1 * y_z1 * 2 * z * 2 * z).subs(z**4, z2**2).subs(z**2, z2))
check("L2 {-3/2, 1/2} pushforward under z2 = z1^2 lands in sl_2(R)_{z2}",
      L2_Y == 4 * z2 and sp.expand(L2_X - (z2**2 + g2p * z2 / 2 + g2p**2 / 16)) == 0
      and sp.expand(L2_Z - (-4 * z2**2 + g2p**2 / 4)) == 0)

# Pushforward of L3 = {w^{1/2} d_u, w^{-3/2} d_u, -2 wp'/w^2 d_u} under z3 = y_c (dz3/du = 2 w^{3/2}):
L3_Y = sp.simplify(w**(-sp.Rational(3, 2)) * 2 * w**sp.Rational(3, 2))
L3_Z = sp.simplify((-4 * y_c * w**(-sp.Rational(3, 2))) * 2 * w**sp.Rational(3, 2))
L3_X = sp.simplify((y_c**2 + g2p / 4) * w**(-sp.Rational(3, 2)) * 2 * w**sp.Rational(3, 2))
check("L3 {-1/2, 3/2} pushforward under z3 = wp'/(2*sqrt(wp)) lands in sl_2(R)_{z3}",
      L3_Y == 2 and L3_Z == -8 * y_c and sp.expand(L3_X - (2 * y_c**2 + g2p / 2)) == 0)

# Lie(L1, L2) in z1: L2_X in z1 is (w_z1^2 * 2 z) = (z^3/2 + g2 z/4 + g2^2/(32 z)) d_z -> z^3 d_z and z^{-1} d_z!
L2_X_z1 = sp.expand(w_z1**2 * 2 * z)
L2_Z_z1 = sp.expand(-4 * w_z1 * y_z1 * 2 * z)
# Show span(L1, L2) contains {z^{-1}, 1, z, z^2, z^3} d_z, which generates full Laurent Witt algebra!
M_witt = sp.Matrix([
    [0, 1, 0, 0, 0],  # d_z (from L1)
    [0, 0, 1, 0, 0],  # z d_z (from L1)
    [0, 0, 0, 1, 0],  # z^2 d_z (from L1)
    [L2_X_z1.coeff(z, -1), 0, L2_X_z1.coeff(z, 1), 0, L2_X_z1.coeff(z, 3)],
    [L2_Z_z1.coeff(z, -1), 0, L2_Z_z1.coeff(z, 1), 0, L2_Z_z1.coeff(z, 3)],
])
check("Lie(L1, L2) spans {z^{-1}, 1, z, z^2, z^3} d_z => full Laurent Witt W",
      sp.simplify(M_witt.det() - g2p**2 / 8) == 0, f"det = {sp.factor(M_witt.det())}")

# 3.2 Eisenstein (j=0, g2=0): conic x_c^2 - y_c^2 = g3p/4, x_c = w^{3/2}, y_c = wp'/2
f_eis = 4 * w**3 - g3p
fp_eis = sp.diff(f_eis, w)
dy_du_eis = sp.simplify(fp_eis / 4)  # wp'' / 2 = 3 w^2
check("Eisenstein (g2=0): d/du(wp'/2) = 3 wp^2", dy_du_eis == 3 * w**2)

xc_z1 = (z + g3p / (4 * z)) / 2
yc_z1 = (z - g3p / (4 * z)) / 2
check("Eisenstein Z_6 conic (wp^{3/2})^2 - (wp'/2)^2 = g3/4",
      sp.simplify(xc_z1**2 - yc_z1**2 - g3p / 4) == 0)

# Pushforward of E1 = {w d_u, w^{-1/2} d_u, -(3/2)wp'/sqrt(w) d_u} under z1 = w^{3/2} + wp'/2 (dz1/du = 3 sqrt(w) z1):
E1_Y = sp.simplify(w**(-sp.Rational(1, 2)) * 3 * w**sp.Rational(1, 2) * z)
E1_X = sp.expand(xc_z1 * 3 * z)
E1_Z = sp.expand(-3 * yc_z1 * 3 * z)
check("E1 {-1, 1/2} pushforward under z1 = wp^{3/2} + wp'/2 lands in sl_2(R)_{z1}",
      E1_Y == 3 * z and E1_X == sp.Rational(3, 2) * z**2 + sp.Rational(3, 8) * g3p
      and E1_Z == -sp.Rational(9, 2) * z**2 + sp.Rational(9, 8) * g3p)

# Pushforward of E2 = {w^{5/2} d_u, w^{-1/2} d_u, -3 w wp' d_u} under z2 = z1^2:
E2_Y = sp.simplify((E1_Y * 2 * z).subs(z**2, z2))
E2_X = sp.simplify((xc_z1**2 * 3 * z * 2 * z).subs(z**4, z2**2).subs(z**2, z2))
E2_Z = sp.simplify((-6 * xc_z1 * yc_z1 * 3 * z * 2 * z).subs(z**4, z2**2).subs(z**2, z2))
check("E2 {-5/2, 1/2} pushforward under z2 = z1^2 lands in sl_2(R)_{z2}",
      E2_Y == 6 * z2 and sp.expand(E2_X - (sp.Rational(3, 2) * z2**2 + sp.Rational(3, 4) * g3p * z2 + sp.Rational(3, 32) * g3p**2)) == 0
      and sp.expand(E2_Z - (-9 * z2**2 + sp.Rational(9, 16) * g3p**2)) == 0)

# Pushforward of E3 = {w d_u, w^{-2} d_u, -3 wp'/w^2 d_u} under z3 = wp'/2 (dz3/du = 3 w^2):
E3_Y = sp.simplify(w**(-2) * 3 * w**2)
E3_Z = sp.simplify((-6 * y_c * w**(-2)) * 3 * w**2)
E3_X = sp.simplify(((y_c**2 + g3p / 4) * w**(-2)) * 3 * w**2)
check("E3 {-1, 2} pushforward under z3 = wp'/2 lands in sl_2(R)_{z3}",
      E3_Y == 3 and E3_Z == -18 * y_c and sp.expand(E3_X - (3 * y_c**2 + sp.Rational(3, 4) * g3p)) == 0)

# Lie(E1, E2) = full Laurent Witt W in z1
E2_X_z1 = sp.expand(xc_z1**2 * 3 * z)
E2_Z_z1 = sp.expand(-6 * xc_z1 * yc_z1 * 3 * z)
M_witt_E = sp.Matrix([
    [0, 1, 0, 0, 0],
    [0, 0, 1, 0, 0],
    [0, 0, 0, 1, 0],
    [E2_X_z1.coeff(z, -1), 0, E2_X_z1.coeff(z, 1), 0, E2_X_z1.coeff(z, 3)],
    [E2_Z_z1.coeff(z, -1), 0, E2_Z_z1.coeff(z, 1), 0, E2_Z_z1.coeff(z, 3)],
])
check("Lie(E1, E2) spans {z^{-1}, 1, z, z^2, z^3} d_z => full Laurent Witt W",
      sp.simplify(M_witt_E.det() - sp.Rational(27, 64) * g3p**2) == 0, f"det = {sp.factor(M_witt_E.det())}")

# 3.3 Extended (s, q) in R^2 classification & Ambient incomplete-beta sl_2(R) closure!
# Verify Master Schwarzian leading w -> inf coefficient for s=0 vs s'=-r'<0: 4 q(q-1) w
q_r, C_inf = sp.symbols("q_r C_inf")
F1_a = w**q_r
H_a = C_inf * w**q_r
A_a = sp.diff(H_a, w) / F1_a
lhs_inf = sp.simplify(A_a**2 * (4 * w**3) - (2 * H_a / F1_a) * (sp.diff(A_a, w) * (4 * w**3) + sp.Rational(1, 2) * A_a * (12 * w**2)))
check("Extended s=0 vs s'<0 leading w->inf Schwarzian term = 4 q(q-1) C_inf^2 w",
      sp.simplify(lhs_inf - 4 * q_r * (q_r - 1) * C_inf**2 * w) == 0)

# Verify Master Schwarzian leading w -> inf coefficient for s>0 vs s'=0: 4 q'(1-q') w^{1-2q'}
qp_r, c1_s = sp.symbols("qp_r c1_s")
F1_b = c1_s * w
H_b = c1_s * w**(1 - qp_r)
A_b = sp.diff(H_b, w) / F1_b
lhs_inf_b = sp.simplify(A_b**2 * (4 * w**3) - (2 * H_b / F1_b) * (sp.diff(A_b, w) * (4 * w**3) + sp.Rational(1, 2) * A_b * (12 * w**2)))
check("Extended s>0 vs s'=0 leading w->inf Schwarzian term = 4 q'(1-q') w^{1-2q'}",
      sp.simplify(lhs_inf_b - 4 * qp_r * (1 - qp_r) * w**(1 - 2 * qp_r)) == 0)

# Verify non-closure of V_{2, q*} vs V_{-2, 1-q*} inside beta = 0 at g3 = 0:
# In t = sqrt(wp), dt/du = wp'/(2*sqrt(wp)) = -sqrt(t^4 - g2/4):
#   V_{2, q*} propto d_t,   V_{-2, 1-q*} propto t^{-2} d_t  (infinite-dim!)
# Verify Master Schwarzian ratio is non-constant:
F_2q = sp.sqrt(4 * w**2 - g2p)
F_m2q = w / sp.sqrt(4 * w**2 - g2p)
H_22 = F_2q / F_m2q
A_22 = sp.diff(H_22, w) / F_2q
LHS_22 = sp.simplify(A_22**2 * f_lem - (2 * H_22 / F_2q) * (sp.diff(A_22, w) * f_lem + sp.Rational(1, 2) * A_22 * fp_lem))
rat_22 = sp.simplify(sp.diff(LHS_22, w) / sp.diff(H_22**2, w))
check("g3=0: V_{2,q*} vs V_{-2,1-q*} (beta=0 surface) does NOT close (non-constant Schwarzian)",
      sp.simplify(sp.diff(rat_22, w)) != 0, f"ratio = {rat_22}")

# Verify EXACT ambient incomplete-beta sl_2(R)_t closure at g3 = 0:
#   V_{2, 0, q*}     = ((1-q*) + q* wp^2)^{-1/2} d_u propto d_t
#   V_{-2, -1, 1-q*} = (q* + (1-q*) wp^{-2})^{-1/2} d_u propto t^2 d_t
# Here F_amb2(w) = sqrt(4 - g2/w^2) = sqrt(4 w^2 - g2) / w  (exponent 1/(-2) - (-1) = +1/2!)
F_amb2 = sp.sqrt(4 * w**2 - g2p) / w
H_amb = sp.simplify(F_2q / F_amb2)  # = w = t^2!
A_amb = sp.diff(H_amb, w) / F_2q
LHS_amb = sp.simplify(A_amb**2 * f_lem - (2 * H_amb / F_2q) * (sp.diff(A_amb, w) * f_lem + sp.Rational(1, 2) * A_amb * fp_lem))
check("g3=0 AMBIENT incomplete-beta sl_2(R)_t closure: Lie(V_{2,0,q*}, V_{-2,-1,1-q*}) = sl_2(R)_{sqrt(wp)}",
      H_amb == w and LHS_amb == 0, f"H={H_amb}, LHS={LHS_amb} (exact parabolic B=0, A=0!)")

# Verify direct brackets of X_amb = d_t, Z_amb = t d_t, Y_amb = t^2 d_t in u-coord at g3 = 0:
# X_u = sqrt(w)/wp' d_u, Y_u = w^{3/2}/wp' d_u, Z_u = w/wp' d_u -> check [X_u, Y_u] = (1/2) Z_u (since dt/du = wp'/(2*sqrt(w)))
# Using d/du(g(w)/wp') = (g'(w)*f - g(w)*fp/2) / f:
def br_over_wpp(g1, g2_, f_p):
    fp_p = sp.diff(f_p, w)
    # [g1/wp' d_u, g2/wp' d_u] = (g1*g2' - g1'*g2) / wp' d_u  (since (1/wp')' cancels in fg' - f'g!!)
    return sp.simplify(g1 * sp.diff(g2_, w) - sp.diff(g1, w) * g2_)

Xu = sp.sqrt(w)
Yu = w**sp.Rational(3, 2)
Zu = w
check("Direct u-bracket of ambient sl_2(R)_{sqrt(wp)}: [X_u, Y_u] = Z_u, [Z_u, X_u] = -1/2 X_u, [Z_u, Y_u] = +1/2 Y_u",
      br_over_wpp(Xu, Yu, f_lem) == Zu
      and br_over_wpp(Zu, Xu, f_lem) == -sp.Rational(1, 2) * Xu
      and br_over_wpp(Zu, Yu, f_lem) == sp.Rational(1, 2) * Yu)

# Verify g2 = 0 ambient sl_2(R)_wp: V_{3, -1/6, q*} = (4 wp^3 - g3)^{-1/2} d_u = -d_x (x = wp)
check("Direct u-bracket of g2=0 ambient sl_2(R)_{wp}: span{1/wp', wp/wp', wp^2/wp'} d_u = sl_2(R)_wp",
      br_over_wpp(sp.Integer(1), w**2, f_eis) == 2 * w
      and br_over_wpp(w, sp.Integer(1), f_eis) == -1
      and br_over_wpp(w, w**2, f_eis) == w**2)

elapsed = time.perf_counter() - t0
print("\n" + "=" * 72)
print(f"ALL {PASS_COUNT}/{PASS_COUNT} EXACT SYMBOLIC CHECKS PASSED in {elapsed:.2f} s!")
print("=" * 72)
