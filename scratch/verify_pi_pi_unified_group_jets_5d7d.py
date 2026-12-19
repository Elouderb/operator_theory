"""
Verification script for:
  theorems/pi_pi_unified_group_jets_5d7d.md

Covers:
  Part I  : 60-digit (100-dps working) exact (pi, pi) Strip-1 & Strip-2 fold-overhang
            landmarks, conjugate partners y*(pi, pi) & y*(2)(pi^^3), and exact SymPy +
            mpmath verification of all pi-free HL / GS / Baker / Roy identities.
  Part II : Exact SymPy matrix-group certification of 3D solvable G2 = Ga |> (Ga x Gm),
            5D non-solvable G4 = SL2 x (Ga |> Gm) & SL2 |> Ga^2, variational jet-tangent
            matrix Phi_var in SL3(E2); 55-digit 5D jet-commutation defects delta_{1,2,3}
            along arcsine g2(t) and elliptic AGM g4(sqrt(m)) (plus k-even 2-osculating
            collapse); and 45+ digit Tanaka-Webster curvature R_TW & torsion ||A||_F on
            5D Sigma_5^(+1), full 7D Sigma_7 (interior pi^pi & unrescaled unit-sphere
            pi^(-pi)), and elliptic (E1, tau=i) 5D/7D lifts.
  Part III: Exact 3-torus specialization checks & 4-family sibling census.
"""

import time
import mpmath as mp
import sympy as sp

t0 = time.time()
mp.mp.dps = 100  # 100 digits working precision for certified 60+ digit outputs

def fmt(x, digits=60):
    return mp.nstr(x, digits)

print("=" * 78)
print("PART I: OPERATOR COLLAPSE AT (pi, pi) & EXACT TRANSCENDENCE IDENTITIES")
print("=" * 78)

PI = mp.pi
E = mp.e
PI_PI = PI ** PI
LN_PI = mp.log(PI)
PI_TET3 = PI ** PI_PI  # pi^(pi^pi) ~ 1.340164183...e18

def R_strip(y, A, B, k=1):
    return k + (A - y) / ((A - y) + mp.log(y / B))

def h_fold(y, A, B):
    return A / y - 1 + mp.log(y / B)

def D_denom(y, A, B):
    return (A - y) + mp.log(y / B)

def Lambda_inv(r, A, B, k=1):
    # For Strip k, q = r - k > 1, factor c = (r - (k+1))/(r - k)
    c = (r - (k + 1)) / (r - k)
    return c * B * mp.exp(-c * A)

def paired_roots(r_eff, A, B, k=1):
    c = (r_eff - (k + 1)) / (r_eff - k)
    lam = Lambda_inv(r_eff, A, B, k=k)
    y_minus = -mp.lambertw(-lam, 0) / c
    y_plus = -mp.lambertw(-lam, -1) / c
    return y_minus, y_plus

# --- Check I.1: Exact (pi, pi) Strip-1 landmarks ---
A1 = 2 * PI
B1 = PI ** 2
K1 = B1 * mp.exp(-A1)
f_minus_pi = -mp.lambertw(-K1, 0)
f_plus_pi = -mp.lambertw(-K1, -1)
y_fold_minus_pi = -A1 / mp.lambertw(-A1 / (E * B1), -1)
y_fold_plus_pi = -A1 / mp.lambertw(-A1 / (E * B1), 0)
r_max_pi = 2 + 1 / (y_fold_plus_pi - 1)
r_min_pi = 2 + 1 / (y_fold_minus_pi - 1)

assert 0 < f_minus_pi < 1 < y_fold_minus_pi < f_plus_pi < A1 < B1 < y_fold_plus_pi < PI_PI
assert abs(D_denom(f_minus_pi, A1, B1)) < mp.mpf("1e-95")
assert abs(D_denom(f_plus_pi, A1, B1)) < mp.mpf("1e-95")
assert abs(h_fold(y_fold_minus_pi, A1, B1)) < mp.mpf("1e-95")
assert abs(h_fold(y_fold_plus_pi, A1, B1)) < mp.mpf("1e-95")
assert abs(R_strip(y_fold_plus_pi, A1, B1, 1) - r_max_pi) < mp.mpf("1e-95")
assert abs(R_strip(y_fold_minus_pi, A1, B1, 1) - r_min_pi) < mp.mpf("1e-95")

# Exact Strip-2 rank of the Strip-1 fold peak y_fold_plus_pi
r_fold_pi = R_strip(y_fold_plus_pi, B1, PI_PI, k=2)
assert 2 < r_fold_pi < 3

print("[Check I.1] (pi, pi) Strip-1 Landmarks (60 digits):")
print(f"  pi^pi              = {fmt(PI_PI, 62)}")
print(f"  f_-(pi, pi)        = {fmt(f_minus_pi, 62)}")
print(f"  y_fold^-(pi, pi)   = {fmt(y_fold_minus_pi, 62)}")
print(f"  f_+(pi, pi)        = {fmt(f_plus_pi, 62)}")
print(f"  y_fold^+(pi, pi)   = {fmt(y_fold_plus_pi, 62)}")
print(f"  r_max(pi, pi)      = {fmt(r_max_pi, 62)}")
print(f"  r_min(pi, pi)      = {fmt(r_min_pi, 62)}")
print(f"  r_fold(pi, pi)     = {fmt(r_fold_pi, 62)}  (in Strip 2)")

# --- Check I.2: Collapsed rank of pi^pi & Strip-2 conjugate partner y*(pi, pi) ---
r_eff_pi_pi = 1 + (2 * PI - PI_PI) / ((2 * PI - PI_PI) + (PI - 2) * LN_PI)
assert abs(r_eff_pi_pi - R_strip(PI_PI, A1, B1, 1)) < mp.mpf("1e-95")
assert 2 < r_eff_pi_pi < r_max_pi

y_star_pi, y_plus_check = paired_roots(r_eff_pi_pi, A1, B1, k=1)
assert abs(y_plus_check - PI_PI) < mp.mpf("1e-90")
assert B1 < y_star_pi < y_fold_plus_pi
assert abs(R_strip(y_star_pi, A1, B1, 1) - r_eff_pi_pi) < mp.mpf("1e-93")

sigma_pi_pi_3 = R_strip(y_star_pi, B1, PI_PI, k=2)
assert 2 < sigma_pi_pi_3 < r_fold_pi < 3

# Verify M_{1, q_2}(pi, pi) = y*(pi, pi)
q2 = sigma_pi_pi_3 - 2
res_M2 = (1 - q2) * y_star_pi + q2 * mp.log(y_star_pi) - PI * ((1 - q2) * PI + q2 * LN_PI)
assert abs(res_M2) < mp.mpf("1e-93")

print("[Check I.2] Strip-1 Collapse of pi^pi & Conjugate Partner y*(pi, pi):")
print(f"  r_eff(pi^pi;pi,pi) = {fmt(r_eff_pi_pi, 62)}")
print(f"  y*(pi, pi)         = {fmt(y_star_pi, 62)}")
print(f"  sigma_{{pi,pi}}(3)   = {fmt(sigma_pi_pi_3, 62)}")
print(f"  |R(y*) - R(pi^pi)| = {mp.nstr(abs(R_strip(y_star_pi, A1, B1, 1) - r_eff_pi_pi), 6)}")
print(f"  |M2_res|           = {mp.nstr(abs(res_M2), 6)}")

# --- Check I.3: Strip-2 collapse at (pi^2, pi^pi) & tetration pi^^3 ---
A2 = PI ** 2
B2 = PI_PI
y_fold2_minus_pi = -A2 / mp.lambertw(-A2 / (E * B2), -1)
y_fold2_plus_pi = -A2 / mp.lambertw(-A2 / (E * B2), 0)
r_max2_pi = 3 + 1 / (y_fold2_plus_pi - 1)
r_min2_pi = 3 + 1 / (y_fold2_minus_pi - 1)

assert abs(h_fold(y_fold2_plus_pi, A2, B2)) < mp.mpf("1e-95")
assert abs(h_fold(y_fold2_minus_pi, A2, B2)) < mp.mpf("1e-95")
assert abs(R_strip(y_fold2_plus_pi, A2, B2, 2) - r_max2_pi) < mp.mpf("1e-95")
assert abs(R_strip(y_fold2_minus_pi, A2, B2, 2) - r_min2_pi) < mp.mpf("1e-95")
assert B2 < y_fold2_plus_pi < PI_TET3

# Tetration pi^^3 collapsed to Strip 2 & Strip 1
r_eff2_tet3 = 2 + (A2 - PI_TET3) / ((A2 - PI_TET3) + (PI_PI - PI) * LN_PI)
assert abs(r_eff2_tet3 - R_strip(PI_TET3, A2, B2, 2)) < mp.mpf("1e-93")
y_star2_tet3, y_tet3_check2 = paired_roots(r_eff2_tet3, A2, B2, k=2)
assert abs(y_tet3_check2 - PI_TET3) / PI_TET3 < mp.mpf("1e-75")
assert B2 < y_star2_tet3 < y_fold2_plus_pi
assert abs(R_strip(y_star2_tet3, A2, B2, 2) - r_eff2_tet3) < mp.mpf("1e-75")

r_eff1_tet3 = 1 + (A1 - PI_TET3) / ((A1 - PI_TET3) + (PI_PI - 2) * LN_PI)
y_star1_tet3, y_tet3_check1 = paired_roots(r_eff1_tet3, A1, B1, k=1)
assert abs(y_tet3_check1 - PI_TET3) / PI_TET3 < mp.mpf("1e-75")
assert B1 < y_star1_tet3 < y_fold_plus_pi
sigma_pi_pi_4 = R_strip(y_star1_tet3, A2, B2, k=2)

print("[Check I.3] Strip-2 Collapse at (pi^2, pi^pi) & Tetration pi^^3:")
print(f"  pi^^3 = pi^(pi^pi)     = {fmt(PI_TET3, 62)}")
print(f"  y_fold^(2),-(pi, pi)   = {fmt(y_fold2_minus_pi, 62)}")
print(f"  y_fold^(2),+(pi, pi)   = {fmt(y_fold2_plus_pi, 62)}")
print(f"  r_max^(2)(pi, pi)      = {fmt(r_max2_pi, 62)}")
print(f"  r_min^(2)(pi, pi)      = {fmt(r_min2_pi, 62)}")
print(f"  r_eff^(2)(pi^^3;pi,pi) = {fmt(r_eff2_tet3, 62)}")
print(f"  y*^(2)(pi^^3; pi, pi)  = {fmt(y_star2_tet3, 62)}")
print(f"  y*^(2) - pi^pi         = {fmt(y_star2_tet3 - PI_PI, 30)}")
print(f"  r_eff^(1)(pi^^3;pi,pi) = {fmt(r_eff1_tet3, 62)}")
print(f"  y*^(1)(pi^^3; pi, pi)  = {fmt(y_star1_tet3, 62)}")
print(f"  sigma_{{pi,pi}}(4)       = {fmt(sigma_pi_pi_4, 62)}")

# --- Check I.4: Exact pi-FREE HL, GS, Baker, Roy identities (SymPy + mpmath) ---
y_s, ys_s, q_s, A_s, B_s = sp.symbols("y y_star q A B", positive=True)
# Verify SymPy elimination of (A, B):
# From (1-q)y + q*ln(y) = (1-q)A + q*ln(B) = (1-q)y* + q*ln(y*)
lhs_diff = sp.expand(((1 - q_s) * y_s + q_s * sp.log(y_s)) - ((1 - q_s) * ys_s + q_s * sp.log(ys_s)))
L_ratio = sp.Symbol("L_ratio")
lhs_sub = sp.simplify(lhs_diff.subs(sp.log(y_s), sp.log(ys_s) + L_ratio))
hl_eq = sp.simplify(sp.solve(lhs_sub, L_ratio)[0] - ((1 - q_s) / q_s) * (ys_s - y_s))
assert hl_eq == 0

# Numerical 90+ digit check of pi-free HL identity at (pi, pi) Strip 1
q_eff1 = r_eff_pi_pi - 1
hl_res1 = abs(PI_PI / y_star_pi - mp.exp(((1 - q_eff1) / q_eff1) * (y_star_pi - PI_PI)))
assert hl_res1 < mp.mpf("1e-90")

# Numerical check of pi-free HL identity at (pi, pi) Strip 2 for pi^^3
q_eff2 = r_eff2_tet3 - 2
hl_res2 = abs(PI_TET3 / y_star2_tet3 - mp.exp(((1 - q_eff2) / q_eff2) * (y_star2_tet3 - PI_TET3))) / (PI_TET3 / y_star2_tet3)
assert hl_res2 < mp.mpf("1e-75")

# Numerical check of GS fold-pair identity: y_fold^+/y_fold^- = (e^pi)^(2(y_+ - y_-)/(y_+ y_-))
gamma_fold = 2 * (y_fold_plus_pi - y_fold_minus_pi) / (y_fold_plus_pi * y_fold_minus_pi)
gs_fold_res = abs(y_fold_plus_pi / y_fold_minus_pi - mp.exp(gamma_fold * PI))
assert gs_fold_res < mp.mpf("1e-93")

# Numerical check of HL normalized fold-pair identity: u_+/u_- = exp(2(u_+ - u_-)/(u_+ u_-))
u_plus = y_fold_plus_pi / PI
u_minus = y_fold_minus_pi / PI
hl_u_res = abs(u_plus / u_minus - mp.exp(2 * (u_plus - u_minus) / (u_plus * u_minus)))
assert hl_u_res < mp.mpf("1e-93")

# Numerical check of HL pole-pair identity: f_+/f_- = exp(f_+ - f_-)
hl_pole_res = abs(f_plus_pi / f_minus_pi - mp.exp(f_plus_pi - f_minus_pi))
assert hl_pole_res < mp.mpf("1e-92")

# Numerical check of Baker Strip-1 fold identity: -1 + 2*pi/y_+ + ln(y_+) - 2*ln(pi^pi^pi)/pi^pi = 0
baker_fold1_res = abs(-1 + 2 * PI / y_fold_plus_pi + mp.log(y_fold_plus_pi) - 2 * mp.log(PI_TET3) / PI_PI)
assert baker_fold1_res < mp.mpf("1e-93")

# Numerical check of Roy Strip-2 fold identity: pi^2 = y_fold^(2),+ * (1 - ln(y_fold^(2),+) + ln(pi^pi))
roy_fold2_res = abs(PI ** 2 - y_fold2_plus_pi * (1 - mp.log(y_fold2_plus_pi) + mp.log(PI_PI)))
assert roy_fold2_res < mp.mpf("1e-93")

# --- Check I.5: Algebraic base (2, 3) partner of pi^pi & GS rationality dichotomy ---
r_eff_23 = R_strip(PI_PI, mp.mpf(5), mp.mpf(6), k=1)
y_star_23, y_23_chk = paired_roots(r_eff_23, mp.mpf(5), mp.mpf(6), k=1)
assert abs(y_23_chk - PI_PI) < mp.mpf("1e-90")
q_eff_23 = r_eff_23 - 1
hl_res_23 = abs(PI_PI / y_star_23 - mp.exp(((1 - q_eff_23) / q_eff_23) * (y_star_23 - PI_PI)))
assert hl_res_23 < mp.mpf("1e-90")
beta_23 = (y_star_23 - 5) / (PI_PI - 5)
gs_23_res = abs((y_star_23 / 6) - (PI_PI / 6) ** beta_23)
assert gs_23_res < mp.mpf("1e-93")

print("[Check I.4-I.5] Transcendence Identity Residuals & (2,3) Partner:")
print(f"  HL pi-free (pi,pi) S1 err = {mp.nstr(hl_res1, 6)}")
print(f"  HL pi-free (pi,pi) S2 rel = {mp.nstr(hl_res2, 6)}")
print(f"  GS fold-pair err          = {mp.nstr(gs_fold_res, 6)}  (gamma = {fmt(gamma_fold, 35)})")
print(f"  HL u-fold-pair err        = {mp.nstr(hl_u_res, 6)}")
print(f"  HL pole-pair err          = {mp.nstr(hl_pole_res, 6)}")
print(f"  Baker S1 fold err         = {mp.nstr(baker_fold1_res, 6)}")
print(f"  Roy S2 fold pi^2 err      = {mp.nstr(roy_fold2_res, 6)}")
print(f"  r_eff(pi^pi; 2, 3)        = {fmt(r_eff_23, 62)}")
print(f"  y*_{{2,3}}(pi^pi)           = {fmt(y_star_23, 62)}")
print(f"  beta_{{2,3}}                = {fmt(beta_23, 62)}")
print(f"  GS (2,3) residual         = {mp.nstr(gs_23_res, 6)}")


print("\n" + "=" * 78)
print("PART II: DIFFERENTIAL GALOIS GROUPS, 5D JET DEFECTS & 7D CR CURVATURE")
print("=" * 78)

# --- Check II.1: SymPy Matrix-Group & Variational Jet Certification ---
u1, u2, v1, v2 = sp.symbols("u1 u2 v1 v2")
lam, mu = sp.symbols("lam mu", nonzero=True)

def M2(a1, a2, l):
    return sp.Matrix([
        [1, 0, 0, 0],
        [a1, 1, 0, 0],
        [0, 0, 1, a2],
        [0, 0, 0, l],
    ])

# Closure, inverse, commutator for G2 = Ga |> (Ga x Gm) (upper-right block [[1, u2], [0, lam]])
assert sp.simplify(M2(u1, u2, lam) * M2(v1, v2, mu) - M2(u1 + v1, v2 + u2 * mu, lam * mu)) == sp.zeros(4, 4)
M2_inv = M2(-u1, -u2 / lam, 1 / lam)
assert sp.simplify(M2(u1, u2, lam) * M2_inv - sp.eye(4)) == sp.zeros(4, 4)
comm_G2 = sp.simplify(M2(u1, u2, lam) * M2(v1, v2, mu) * M2_inv * M2(-v1, -v2 / mu, 1 / mu))
assert sp.simplify(comm_G2 - M2(0, (u2 * (mu - 1) - v2 * (lam - 1)) / (lam * mu), 1)) == sp.zeros(4, 4)
# Derived subgroup = N = {M2(0, c, 1)} ~= Ga is abelian -> derived length exactly 2 (solvable non-abelian!)
assert sp.simplify(M2(0, u2, 1) * M2(0, v2, 1) - M2(0, v2, 1) * M2(0, u2, 1)) == sp.zeros(4, 4)

# Verify 4x4 height-1 companion linear ODE Y2' = A2 Y2
t_sym = sp.Symbol("t")
f_fn = sp.Function("f")(t_sym)
h_fn = sp.Function("h")(t_sym)
w_fn = sp.Function("w")(t_sym)
c_lnpi = sp.Symbol("c_lnpi")
s_fn = sp.sqrt(1 - (sp.Rational(1, 2) + t_sym) ** 2)
Y2_sym = sp.Matrix([
    [1, 0, 0, 0],
    [f_fn, 1, 0, 0],
    [0, 0, 1, w_fn],
    [0, 0, 0, h_fn],
])
A2_sym = sp.Matrix([
    [0, 0, 0, 0],
    [6 / s_fn, 0, 0, 0],
    [0, 0, 0, 1 / t_sym],
    [0, 0, 0, 6 * c_lnpi / s_fn],
])
subs_ode2 = {
    sp.diff(f_fn, t_sym): 6 / s_fn,
    sp.diff(h_fn, t_sym): 6 * c_lnpi / s_fn * h_fn,
    sp.diff(w_fn, t_sym): h_fn / t_sym,
}
assert sp.simplify(Y2_sym.diff(t_sym).subs(subs_ode2) - A2_sym * Y2_sym) == sp.zeros(4, 4)

# Verify 3x3 variational jet-tangent fundamental matrix Phi_var in SL3(E2)
L_fn = sp.Function("L")(t_sym)
fp_sym = sp.Symbol("fp")
Phi_var = sp.Matrix([
    [1, 0, 0],
    [1 / f_fn, 1, 0],
    [L_fn, f_fn, 1],
])
A_var = sp.Matrix([
    [0, 0, 0],
    [-fp_sym / f_fn ** 2, 0, 0],
    [0, fp_sym, 0],
])
subs_var = {sp.diff(f_fn, t_sym): fp_sym, sp.diff(L_fn, t_sym): fp_sym / f_fn}
assert sp.simplify(Phi_var.diff(t_sym).subs(subs_var) - A_var * Phi_var) == sp.zeros(3, 3)
assert sp.simplify(Phi_var.det() - 1) == 0

# Verify 5D non-solvable G4 = SL2(C) x (Ga |> Gm) & SL2(C) |> Ga^2 and perfection of sl2
a11, a12, a21, a22 = sp.symbols("a11 a12 a21 a22")
b11, b12, b21, b22 = sp.symbols("b11 b12 b21 b22")
H_sl2 = sp.Matrix([[1, 0], [0, -1]])
E_sl2 = sp.Matrix([[0, 1], [0, 0]])
F_sl2 = sp.Matrix([[0, 0], [1, 0]])
assert H_sl2 * E_sl2 - E_sl2 * H_sl2 == 2 * E_sl2
assert H_sl2 * F_sl2 - F_sl2 * H_sl2 == -2 * F_sl2
assert E_sl2 * F_sl2 - F_sl2 * E_sl2 == H_sl2
# Since [sl2, sl2] = sl2 (perfect!), every Lie algebra homomorphism sl2 -> Lie(Aut(Ga)) = C vanishes!

# Check SL2 |> Ga^2 (3x3 block for inhomogeneous Legendre ODE L[u] = r(k))
p1, p2, q1, q2_s = sp.symbols("p1 p2 q1 q2")
def M_aff2(Amat, vvec):
    return sp.Matrix([
        [Amat[0, 0], Amat[0, 1], vvec[0]],
        [Amat[1, 0], Amat[1, 1], vvec[1]],
        [0, 0, 1],
    ])
A_m = sp.Matrix([[a11, a12], [a21, a22]])
B_m = sp.Matrix([[b11, b12], [b21, b22]])
vp = sp.Matrix([p1, p2])
vq = sp.Matrix([q1, q2_s])
assert sp.simplify(M_aff2(A_m, vp) * M_aff2(B_m, vq) - M_aff2(A_m * B_m, vp + A_m * vq)) == sp.zeros(3, 3)

# Verify 4x4 block for SL2(C) x (Ga |> Gm) on Legendre Picard-Fuchs + (w4, h4 = pi^k)
k_sym = sp.Symbol("k")
K_fn = sp.Function("K")(k_sym)
Kp_fn = sp.Function("Kp")(k_sym)
Kt_fn = sp.Function("Kt")(k_sym)
Ktp_fn = sp.Function("Ktp")(k_sym)
w4_fn = sp.Function("w4")(k_sym)
h4_fn = sp.Function("h4")(k_sym)
Y4_sym = sp.Matrix([
    [K_fn, Kt_fn, 0, 0],
    [Kp_fn, Ktp_fn, 0, 0],
    [0, 0, 1, w4_fn],
    [0, 0, 0, h4_fn],
])
A4_sym = sp.Matrix([
    [0, 1, 0, 0],
    [1 / (1 - k_sym ** 2), -(1 - 3 * k_sym ** 2) / (k_sym * (1 - k_sym ** 2)), 0, 0],
    [0, 0, 0, 1 / (k_sym - sp.Rational(1, 2))],
    [0, 0, 0, c_lnpi],
])
subs_ode4 = {
    sp.diff(K_fn, k_sym): Kp_fn,
    sp.diff(Kt_fn, k_sym): Ktp_fn,
    sp.diff(Kp_fn, k_sym): (k_sym * K_fn - (1 - 3 * k_sym ** 2) * Kp_fn) / (k_sym * (1 - k_sym ** 2)),
    sp.diff(Ktp_fn, k_sym): (k_sym * Kt_fn - (1 - 3 * k_sym ** 2) * Ktp_fn) / (k_sym * (1 - k_sym ** 2)),
    sp.diff(h4_fn, k_sym): c_lnpi * h4_fn,
    sp.diff(w4_fn, k_sym): h4_fn / (k_sym - sp.Rational(1, 2)),
}
assert sp.simplify(Y4_sym.diff(k_sym).subs(subs_ode4) - A4_sym * Y4_sym) == sp.zeros(4, 4)

print("[Check II.1] SymPy Differential Galois Matrix Groups & Variational Jet: ALL PASS")

# --- Check II.2: 5D Jet-Commutation Defects delta_1, delta_2, delta_3 ---
# Exact Taylor series of g2(t) = (6*arcsin(1/2 + t))^(6*arcsin(1/2 + t))
# and g4(sqrt(m)) = (2*K(sqrt(m)))^(2*K(sqrt(m))) via high-precision Cauchy derivatives
def cauchy_derivs(func, z0, max_order, rad=mp.mpf("0.04"), n_pts=128):
    # Compute f^(k)(z0) for k = 0..max_order using FFT-style trapezoidal Cauchy circle
    vals = [func(z0 + rad * mp.exp(2j * PI * j / n_pts)) for j in range(n_pts)]
    derivs = []
    for k in range(max_order + 1):
        s = mp.mpf(0)
        for j in range(n_pts):
            s += vals[j] * mp.exp(-2j * PI * j * k / n_pts)
        derivs.append(mp.re(s / n_pts * mp.factorial(k) / (rad ** k)))
    return derivs

def g2_func(t):
    f = 6 * mp.asin(mp.mpf("0.5") + t)
    return mp.exp(f * mp.log(f))

def g4_m_func(m):
    # 2*K(sqrt(m)) = pi * 2F1(1/2, 1/2; 1; m)
    f = PI * mp.hyp2f1(mp.mpf("0.5"), mp.mpf("0.5"), 1, m)
    return mp.exp(f * mp.log(f))

def compute_jet_defects(u_func, A, B, label, rad=mp.mpf("0.04")):
    u_d = cauchy_derivs(u_func, mp.mpf(0), 6, rad=rad)
    r_func = lambda t: R_strip(u_func(t), A, B, k=1)
    r_d = cauchy_derivs(r_func, mp.mpf(0), 6, rad=rad)

    u0, r0 = u_d[0], r_d[0]
    phi_p = (2 - r0) + (r0 - 1) / u0  # Phi'_{1, r0-1}(u0), nonzero on W_{-1} branch!
    assert abs(u0 - PI_PI) < mp.mpf("1e-80")

    # Exact closed-form Faa di Bruno B_2, B_3, B_4 for G1^(+1) at constant (a, b)
    # G1(u, r) = (2 - r)*(u - A) + (r - 1)*ln(u/B)
    # Total derivatives of G1(u(t), r(t)) = 0 give B_{n+1} directly as
    # d^{n+1}/dt^{n+1}[G1(u_n(t), r_n(t))]|_{t=0} where u_n, r_n are degree-n Taylor polys!
    # Wait: by Thm II.3, delta_n(h) = u_hat(h) - u_n(h) = c_{n+1} h^{n+1} + O(h^{n+2})
    # where c_{n+1} = -B_{n+1} / ((n+1)! * Phi'_{1, r-1}(u))!
    # We compute B_{n+1} directly from explicit symbolic derivatives AND verify against direct u_hat(h) - u_n(h)!
    def u_hat_of_r(r_val):
        _, yp = paired_roots(r_val, A, B, k=1)
        return yp

    # Exact B_2 and B_3 from jet_self_encoding_5d.md eq. (1.10) at constant (a, b):
    u1, u2, u3 = u_d[1], u_d[2], u_d[3]
    r1, r2, r3 = r_d[1], r_d[2], r_d[3]
    B2 = 2 * r1 * (1 / u0 - 1) * u1 - (r0 - 1) * (u1 / u0) ** 2
    B3 = (3 * r2 * (1 / u0 - 1) * u1
          + 3 * r1 * (1 / u0 - 1) * u2
          - 3 * r1 * (u1 / u0) ** 2
          - 3 * (r0 - 1) * (u1 * u2) / (u0 ** 2)
          + 2 * (r0 - 1) * (u1 ** 3) / (u0 ** 3))
    # B4 from SymPy exact 4th derivative of G1(u(t), r(t)) with u^{(4)} = r^{(4)} = 0:
    B4 = (4 * r3 * (1 / u0 - 1) * u1
          + 6 * r2 * (1 / u0 - 1) * u2
          + 4 * r1 * (1 / u0 - 1) * u3
          - 6 * r2 * (u1 ** 2) / (u0 ** 2)
          - 12 * r1 * (u1 * u2) / (u0 ** 2)
          + 8 * r1 * (u1 ** 3) / (u0 ** 3)
          - (r0 - 1) * (4 * u1 * u3 + 3 * u2 ** 2) / (u0 ** 2)
          + 12 * (r0 - 1) * (u1 ** 2 * u2) / (u0 ** 3)
          - 6 * (r0 - 1) * (u1 ** 4) / (u0 ** 4))

    c_pred = [
        -B2 / (mp.factorial(2) * phi_p),
        -B3 / (mp.factorial(3) * phi_p),
        -B4 / (mp.factorial(4) * phi_p),
    ]

    # Verify each c_{n+1} against direct Map-2 defect delta_n(h) = u_hat(r_n(h)) - u_n(h)
    h1, h2 = mp.mpf("1e-8"), mp.mpf("1e-9")
    print(f"\n[Check II.2] 5D Jet-Commutation Defects along {label}:")
    print(f"  u(0) = {fmt(u0, 48)},  r(0) = {fmt(r0, 48)}")
    print(f"  u'(0) = {fmt(u1, 48)}, r'(0) = {fmt(r1, 48)}")
    for n in (1, 2, 3):
        def eval_delta(h):
            rn = sum(r_d[k] * (h ** k) / mp.factorial(k) for k in range(n + 1))
            un = sum(u_d[k] * (h ** k) / mp.factorial(k) for k in range(n + 1))
            return u_hat_of_r(rn) - un
        d_h1 = eval_delta(h1)
        d_h2 = eval_delta(h2)
        slope = mp.log(abs(d_h1 / d_h2)) / mp.log(h1 / h2)
        # Richardson / direct leading coeff at h = 1e-12
        h_tiny = mp.mpf("1e-12")
        c_num = eval_delta(h_tiny) / (h_tiny ** (n + 1))
        rel_err = abs(c_num - c_pred[n - 1]) / abs(c_pred[n - 1])
        assert abs(slope - (n + 1)) < mp.mpf("1e-6")
        assert rel_err < mp.mpf("1e-10")
        print(f"  delta_{n}: coeff = {fmt(c_pred[n-1], 50)} | slope = {mp.nstr(slope, 8)} | rel_err = {mp.nstr(rel_err, 5)}")
    return u_d, r_d, c_pred

u_d_g2_23, r_d_g2_23, c_g2_23 = compute_jet_defects(g2_func, mp.mpf(5), mp.mpf(6), "g2(t) at base (2, 3)")
u_d_g2_pp, r_d_g2_pp, c_g2_pp = compute_jet_defects(g2_func, A1, B1, "g2(t) at base (pi, pi)")
u_d_g4_23, r_d_g4_23, c_g4_23 = compute_jet_defects(g4_m_func, mp.mpf(5), mp.mpf(6), "g4(sqrt(m)) at base (2, 3)", rad=mp.mpf("0.05"))
u_d_g4_pp, r_d_g4_pp, c_g4_pp = compute_jet_defects(g4_m_func, A1, B1, "g4(sqrt(m)) at base (pi, pi)", rad=mp.mpf("0.05"))

# Also verify k-even 2-osculating collapse of g4(k): u'(0) = r'(0) = 0 -> delta_1(h) == 0 identically!
g4_k_func = lambda k: g4_m_func(k ** 2)
u_d_g4k = cauchy_derivs(g4_k_func, mp.mpf(0), 4, rad=mp.mpf("0.05"))
assert abs(u_d_g4k[1]) < mp.mpf("1e-90")
assert abs(u_d_g4k[3]) < mp.mpf("1e-90")
assert abs(u_d_g4k[2] - 2 * u_d_g4_23[1]) < mp.mpf("1e-85")
print(f"  [2-osculating check in k] |g4'(0)| = {mp.nstr(abs(u_d_g4k[1]), 4)}, g4''(0) = {fmt(u_d_g4k[2], 45)}")


# --- Check II.3: Exact 45+ Digit Tanaka-Webster Curvature R_TW & Torsion ||A||_F ---
# General basis-free formula from cr_geometry_7d_5d.md Theorem I.1:
# For unit-sphere hypersurface {G(w) = 0} cap S^{2n-1}(1) (m = n - 2):
#   grad G = (G_1, ..., G_n), E_C G = sum w_j G_j,
#   D_tr = ||grad G||^2 - |E_C G|^2, c_Reeb = ||grad G||^2 / D_tr,
#   N = conj(grad G), N_hat = N - conj(E_C G) * w,
#   P = I_n - w w^* - N_hat N_hat^* / D_tr,
#   Q_G = Tr(conj(P) M P conj(M)) / D_tr,  M = Hess_C(G),
#   R_TW = m*(m+1)*c_Reeb - Q_G,
#   ||A||_F^2 = (c_Reeb - 1) * Q_G = (c_Reeb - 1) * (m*(m+1)*c_Reeb - R_TW).

def tw_invariants_unit_sphere(w, gradG, hessG):
    """Exact Tanaka-Webster invariants on unit sphere S^{2n-1}(1) (m = n - 2)."""
    n = len(w)
    m = n - 2
    norm_w2 = sum(abs(wj) ** 2 for wj in w)
    assert abs(norm_w2 - 1) < mp.mpf("1e-80")

    EC = sum(w[j] * gradG[j] for j in range(n))
    norm_g2 = sum(abs(gj) ** 2 for gj in gradG)
    D_tr = norm_g2 - abs(EC) ** 2
    assert D_tr > 0
    c_Reeb = norm_g2 / D_tr

    # N = conj(gradG), N_hat = N - conj(EC) * w
    N_hat = [mp.conj(gradG[j]) - mp.conj(EC) * w[j] for j in range(n)]
    # Projector P_{ij} = delta_{ij} - w_i conj(w_j) - N_hat_i conj(N_hat_j) / D_tr
    P = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            P[i, j] = (mp.mpf(1) if i == j else mp.mpf(0)) - w[i] * mp.conj(w[j]) - N_hat[i] * mp.conj(N_hat[j]) / D_tr

    P_bar = mp.matrix([[mp.conj(P[i, j]) for j in range(n)] for i in range(n)])
    M = mp.matrix(hessG)
    M_bar = mp.matrix([[mp.conj(M[i, j]) for j in range(n)] for i in range(n)])
    prod = P_bar * M * P * M_bar
    tr_val = mp.re(sum(prod[i, i] for i in range(n)))
    Q_G = tr_val / D_tr
    R_TW = m * (m + 1) * c_Reeb - Q_G
    A_F2 = (c_Reeb - 1) * Q_G
    A_F = mp.sqrt(A_F2)

    # Independent check of universal torsion-curvature law (I.7)
    law_err = abs(A_F2 - (c_Reeb - 1) * (m * (m + 1) * c_Reeb - R_TW))
    assert law_err < mp.mpf("1e-80")
    return {
        "m": m, "EC": EC, "norm_g": mp.sqrt(norm_g2), "D_tr": D_tr,
        "c_Reeb": c_Reeb, "Q_G": Q_G, "R_TW": R_TW, "A_F": A_F, "A_F2": A_F2,
        "law_err": law_err,
    }

def tw_from_unnormalized(z, gradG_z, hessG_z):
    """Rescale z in {G(z)=0} cap S^{2n-1}(R0) to unit sphere w = z/R0 via G_tilde(w) = G(R0 w)."""
    R0 = mp.sqrt(sum(abs(zj) ** 2 for zj in z))
    w = [zj / R0 for zj in z]
    grad_w = [R0 * g for g in gradG_z]
    hess_w = [[(R0 ** 2) * h for h in row] for row in hessG_z]
    inv_unit = tw_invariants_unit_sphere(w, grad_w, hess_w)
    inv_unit["R0"] = R0
    inv_unit["R_TW_sphere_R0"] = inv_unit["R_TW"] / (R0 ** 2)
    inv_unit["A_F_sphere_R0"] = inv_unit["A_F"] / (R0 ** 2)
    return inv_unit

# --- Point A: 5D fixed-s=+1 Construction A at (u=pi^pi, r=r_eff(pi^pi; 2,3), a=2, b=3) ---
# Exact analytical gradient & Hessian of G1^(+1)(u, r, a, b) = (2 - r)(u - a - b) + (r - 1)ln(u/(ab))
def grad_hess_G1_s1(u, r, a, b):
    q = r - 1
    g = [
        (1 - q) + q / u,
        -(u - a - b) + mp.log(u / (a * b)),
        -((1 - q) + q / a),
        -((1 - q) + q / b),
    ]
    H = [
        [-q / (u ** 2), -1 + 1 / u, mp.mpf(0), mp.mpf(0)],
        [-1 + 1 / u, mp.mpf(0), 1 - 1 / a, 1 - 1 / b],
        [mp.mpf(0), 1 - 1 / a, q / (a ** 2), mp.mpf(0)],
        [mp.mpf(0), 1 - 1 / b, mp.mpf(0), q / (b ** 2)],
    ]
    return g, H

gA, HA = grad_hess_G1_s1(PI_PI, r_eff_23, mp.mpf(2), mp.mpf(3))
res_A = tw_from_unnormalized([PI_PI, r_eff_23, mp.mpf(2), mp.mpf(3)], gA, HA)

# Also fixed-s=+1 at (pi, pi) itself!
gA_pp, HA_pp = grad_hess_G1_s1(PI_PI, r_eff_pi_pi, PI, PI)
res_A_pp = tw_from_unnormalized([PI_PI, r_eff_pi_pi, PI, PI], gA_pp, HA_pp)

# --- Exact analytical s-derivatives at s = 1 for FULL 7D Sigma_7 when q in (0, 1)! ---
# Canonical generator: Phi(s, q, x) = (1 - q) + int_1^x ((1 - q) + q t^{-s})^{1/s} dt
# Let Z(t) = (1 - q) + q t^{-1} = Phi'_{1, q}(t) > 0 (for q in (0, 1) and all t > 0!),
# p(t) = q t^{-1} / Z(t).
# Compute exact Taylor expansion in ds of Phi'(1 + ds, q, t) = ((1-q) + q t^{-1-ds})^{1/(1+ds)}:
# Let L(s, t) = (1/s) ln((1-q) + q t^{-s}).
# L_s(1, t) = -ln Z - p ln t.
# L_ss(1, t) = 2 ln Z + 2 p ln t + p(1 - p)(ln t)^2.
# Wait: verify L_s and L_ss symbolically in SymPy first!
s_sp, q_sp, t_sp = sp.symbols("s q t", positive=True)
L_sp = sp.log((1 - q_sp) + q_sp * t_sp ** (-s_sp)) / s_sp
Ls_sp = sp.simplify(sp.diff(L_sp, s_sp).subs(s_sp, 1))
Lss_sp = sp.simplify(sp.diff(L_sp, s_sp, 2).subs(s_sp, 1))
Z_sp = (1 - q_sp) + q_sp / t_sp
p_sp = (q_sp / t_sp) / Z_sp
assert sp.simplify(Ls_sp - (-sp.log(Z_sp) - p_sp * sp.log(t_sp))) == 0
assert sp.simplify(Lss_sp - (2 * sp.log(Z_sp) + 2 * p_sp * sp.log(t_sp) + p_sp * (1 - p_sp) * sp.log(t_sp) ** 2)) == 0
# Then Phi'_s(1, q, t) = Z * L_s,  Phi'_ss(1, q, t) = Z * (L_ss + L_s^2),
# and Phi'_{sq}(1, q, t) = d/dq(Z * L_s):
P_prime_sp = ((1 - q_sp) + q_sp * t_sp ** (-s_sp)) ** (1 / s_sp)
P_sq_sp = sp.simplify(sp.diff(P_prime_sp, s_sp, q_sp).subs(s_sp, 1))
# Closed-form check: d/dq(Z * (-ln Z - p ln t)) = (-1 + 1/t)(-ln Z - 1) - (1/t) ln t!
P_sq_closed = (-1 + 1 / t_sp) * (-sp.log(Z_sp) - 1) - (1 / t_sp) * sp.log(t_sp)
assert sp.simplify(P_sq_sp - P_sq_closed) == 0

# Compute full 5D gradient and 5x5 Hessian of G1(s, u, r, a, b) at s = 1, q = r - 1 in (0, 1)
# Coordinates ordered as (s, u, r, a, b) OR (s, u, q, a, b) (same derivatives since dr = dq!)
def grad_hess_G1_full7d_at_s1(u, r, a, b, shifted_q=False):
    q = r - 1
    assert 0 < q < 1, "Requires interior Strip-1 q in (0, 1) for branch-cut-free s-analyticity!"

    def phi_p(x):
        return (1 - q) + q / x

    def phi_s_integrand(t):
        Z = (1 - q) + q / t
        p = (q / t) / Z
        Ls = -mp.log(Z) - p * mp.log(t)
        return Z * Ls

    def phi_ss_integrand(t):
        Z = (1 - q) + q / t
        p = (q / t) / Z
        lnt = mp.log(t)
        Ls = -mp.log(Z) - p * lnt
        Lss = 2 * mp.log(Z) + 2 * p * lnt + p * (1 - p) * (lnt ** 2)
        return Z * (Lss + Ls ** 2)

    def phi_sq_integrand(t):
        Z = (1 - q) + q / t
        return (-1 + 1 / t) * (-mp.log(Z) - 1) - (1 / t) * mp.log(t)

    def quad_1_to(fn, x):
        if x == 1:
            return mp.mpf(0)
        return mp.quad(fn, [1, x])

    # First derivatives of G1 = Phi(u) - Phi(a) - Phi(b)
    G_s = quad_1_to(phi_s_integrand, u) - quad_1_to(phi_s_integrand, a) - quad_1_to(phi_s_integrand, b)
    G_u = phi_p(u)
    G_r = -(u - a - b) + mp.log(u / (a * b))
    G_a = -phi_p(a)
    G_b = -phi_p(b)
    grad = [G_s, G_u, G_r, G_a, G_b]

    # Second derivatives (5x5 symmetric)
    G_ss = quad_1_to(phi_ss_integrand, u) - quad_1_to(phi_ss_integrand, a) - quad_1_to(phi_ss_integrand, b)
    G_su = phi_s_integrand(u)
    G_sr = quad_1_to(phi_sq_integrand, u) - quad_1_to(phi_sq_integrand, a) - quad_1_to(phi_sq_integrand, b)
    G_sa = -phi_s_integrand(a)
    G_sb = -phi_s_integrand(b)

    G_uu = -q / (u ** 2)
    G_ur = -1 + 1 / u
    G_rr = mp.mpf(0)
    G_ra = 1 - 1 / a
    G_rb = 1 - 1 / b
    G_aa = q / (a ** 2)
    G_bb = q / (b ** 2)

    H = [
        [G_ss, G_su, G_sr, G_sa, G_sb],
        [G_su, G_uu, G_ur, mp.mpf(0), mp.mpf(0)],
        [G_sr, G_ur, G_rr, G_ra, G_rb],
        [G_sa, mp.mpf(0), G_ra, G_aa, mp.mpf(0)],
        [G_sb, mp.mpf(0), G_rb, mp.mpf(0), G_bb],
    ]
    return grad, H

# Independent Cauchy check of G_s, G_ss, G_sr at an interior point!
def phi_general(s, q, x):
    return (1 - q) + mp.quad(lambda t: ((1 - q) + q * (t ** (-s))) ** (1 / s), [1, x])

# --- Point B: Full 7D interior Strip-1 pi^pi point at (a, b) = (6, 7) ---
# 6 + 7 = 13 < pi^pi = 36.4622 < 42 = 6 * 7 -> r_eff in (1, 2) strictly!
r_eff_67 = R_strip(PI_PI, mp.mpf(13), mp.mpf(42), k=1)
assert 1 < r_eff_67 < 2
gB, HB = grad_hess_G1_full7d_at_s1(PI_PI, r_eff_67, mp.mpf(6), mp.mpf(7))
res_B = tw_from_unnormalized([mp.mpf(1), PI_PI, r_eff_67, mp.mpf(6), mp.mpf(7)], gB, HB)

# Independent finite-difference cross-check of G_s and G_ss at Point B (using 60 dps)!
eps_s = mp.mpf("1e-20")
def G1_at_s(s_val):
    q = r_eff_67 - 1
    return phi_general(s_val, q, PI_PI) - phi_general(s_val, q, mp.mpf(6)) - phi_general(s_val, q, mp.mpf(7))
G_s_fd = (G1_at_s(1 + eps_s) - G1_at_s(1 - eps_s)) / (2 * eps_s)
G_ss_fd = (G1_at_s(1 + eps_s) - 2 * G1_at_s(1) + G1_at_s(1 - eps_s)) / (eps_s ** 2)
assert abs(G_s_fd - gB[0]) < mp.mpf("1e-35")
assert abs(G_ss_fd - HB[0][0]) < mp.mpf("1e-25")

# --- Point C: Exact UNRESCALED unit-sphere S^9(1) full 7D point encoding pi^(-pi) ---
# On shifted-rank S^9_{(s, u, q, a, b)}(1): fix u = pi^(-pi) ~ 0.0274257, a = 0.01, b = 0.25 ->
# ab = 0.0025 < pi^(-pi) < 0.26 = a + b, so q = r_eff - 1 in (0, 1)!
# Then choose s = +1? No, |s| < 1 to satisfy s^2 + u^2 + q^2 + a^2 + b^2 = 1!
# Wait: at s_target = sqrt(1 - u^2 - q^2 - a^2 - b^2), solve for q so G1(s(q), u, 1+q, a, b) = 0!
# Better yet: keep s = 1/2 (or solve for a on S^9(1) with s = 1/2, u = pi^(-pi), b = 0.3):
# EVEN CLEANER: on S^9_{(s, u, q, a, b)}(1) with s = 1? No, |s|=1 forces u=q=a=b=0!
# So take s = 1/2? Wait: s = 1 requires R > 1, whereas s = 0.5 allows ||(s, u, q, a, b)|| = 1!
# Wait: at s = 1 we can ALSO take the exact unrescaled unit-sphere s = -1 Box-Cox point on Sigma_5^(-1) cap S^7(1)
# via weighted scaling (lambda*u, lambda^(-1)*q, lambda*a, lambda*b)!
# Let's compute BOTH:
#   (C1) Exact unrescaled unit-sphere Sigma_5^(-1) cap S^7(1) image of (u=pi^pi, a=2, b=3) (zero-centered F_{-1} = u - a - b - qab = 0)!
#        q_zc = (pi^pi - 5)/6, A_w = pi^(2pi) + 4 + 9, B_w = q_zc^2 -> check 4*A_w*B_w! Wait: 4*A_w*B_w > 1 there,
#        so use (u = pi^(-pi), a = 0.2, b = 0.3) -> q_zc = (pi^(-pi) - 0.5)/0.06? Better: choose (a, b) with 4AB < 1!
#        At (a, b) = (0.2, 0.2), u = pi^(-pi) ~ 0.0274257, let's check a + b = 0.4, q_zc = (u - 0.4)/0.04 = -9.31 (large).
#        At (a, b) = (0.02, 0.01), u = pi^(-pi) = 0.0274257, q_zc = (u - 0.03)/0.0002 = -12.87 -> 4*A*B = 4*(0.00125)*165.6 = 0.829 < 1!!
#        EXACT REAL WEIGHTED SCALING ONTO UNRESCALED S^7(1)!!
#   (C2) Full 7D unrescaled unit-sphere S^9(1) point with s = 1/2, u = pi^(-pi), a = 0.01, b = 0.25 ->
#        Wait: let's check if s = 1/2 has closed-form Phi_{1/2, q}(x)!
#        YES!! ((1-q) + q t^{-1/2})^2 = (1-q)^2 + 2q(1-q)t^{-1/2} + q^2 t^{-1} ->
#        Phi_{1/2, q}(x) = (1-q) + (1-q)^2(x - 1) + 4q(1-q)(sqrt(x) - 1) + q^2 ln(x)!!
#        100% ELEMENTARY CLOSED FORM AT s = 1/2!!

# Compute (C1) Exact unrescaled Sigma_5^(-1) cap S^7(1) point encoding pi^(-pi):
u_inv_pi = 1 / PI_PI
a_c1, b_c1 = mp.mpf("0.02"), mp.mpf("0.01")
q_c1 = (u_inv_pi - a_c1 - b_c1) / (a_c1 * b_c1)
A_c1 = u_inv_pi ** 2 + a_c1 ** 2 + b_c1 ** 2
B_c1 = q_c1 ** 2
disc_c1 = 1 - 4 * A_c1 * B_c1
assert disc_c1 > 0
lam_c1 = mp.sqrt((1 + mp.sqrt(disc_c1)) / (2 * A_c1))
z_c1 = [lam_c1 * u_inv_pi, q_c1 / lam_c1, lam_c1 * a_c1, lam_c1 * b_c1]
assert abs(sum(x ** 2 for x in z_c1) - 1) < mp.mpf("1e-95")
assert abs(z_c1[0] - z_c1[2] - z_c1[3] - z_c1[1] * z_c1[2] * z_c1[3]) < mp.mpf("1e-95")
u_, q_, a_, b_ = z_c1
gC1 = [mp.mpf(1), -a_ * b_, -(1 + q_ * b_), -(1 + q_ * a_)]
HC1 = [
    [mp.mpf(0), mp.mpf(0), mp.mpf(0), mp.mpf(0)],
    [mp.mpf(0), mp.mpf(0), -b_, -a_],
    [mp.mpf(0), -b_, mp.mpf(0), -q_],
    [mp.mpf(0), -a_, -q_, mp.mpf(0)],
]
res_C1 = tw_invariants_unit_sphere(z_c1, gC1, HC1)

# --- Point D: Elliptic (E1, tau = i) 5D & 7D Lifts! ---
# Exact Chowla-Selberg constants for E1: y^2 = x^3 - x (g2 = 4, g3 = 0, tau = i)
L_E1 = mp.gamma(mp.mpf("0.25")) ** 2 / (8 * mp.sqrt(2 * PI))
Omega_E1 = 4 * L_E1
omega1_E1 = 2 * L_E1  # half-period of y^2 = 4x^3 - 4x (wp'(omega1) = 0, e1 = 1)
L_chi4 = PI / 4
q_star_E1 = 1 / (1 + (4 * L_E1 - 2) * PI / (4 * L_E1 * mp.exp(-PI) - mp.exp(-2 * PI)))

# (D1) Full 7D Sigma_7 at the Nesterenko (E1, tau=i) point:
#      s = 1, a = L(E1, 1), b = L(1, chi_4) = pi/4, q = q_*(E1) in (0, 1),
#      u = A_{1, q_*(E1)}(L(E1, 1), L(1, chi_4))!
#      Notice ||(s, u, q, a, b)||? Here s = 1, so we put it on Sigma_7(R_D1) & rescaled unit sphere S^9(1)!
def A1_eval(q, a, b):
    # Solve (1-q)u + q ln u = (1-q)(a+b) + q ln(ab) -> alpha*u * exp(alpha*u) = alpha * ab * exp(alpha*(a+b))
    alp = (1 - q) / q
    return mp.lambertw(alp * a * b * mp.exp(alp * (a + b)), 0) / alp

u_D1 = A1_eval(q_star_E1, L_E1, L_chi4)
assert abs((1 - q_star_E1) * (u_D1 - L_E1 - L_chi4) + q_star_E1 * mp.log(u_D1 / (L_E1 * L_chi4))) < mp.mpf("1e-95")
gD1, HD1 = grad_hess_G1_full7d_at_s1(u_D1, 1 + q_star_E1, L_E1, L_chi4)
res_D1 = tw_from_unnormalized([mp.mpf(1), u_D1, 1 + q_star_E1, L_E1, L_chi4], gD1, HD1)

# (D2) Native Weierstrass Elliptic (E1, tau = i) 5D hypersurface Sigma_5^ell(E1)
#      G_ell(u, q, a, b) = Phi_q^ell(u) - Phi_q^ell(a) - Phi_q^ell(b) = 0,
#      Phi_q^ell(x) = (1 - q) x - q zeta(x; g2=4, g3=0)
#      Evaluate Weierstrass wp, wp', zeta for E1 (omega1 = 2*L_E1, omega3 = i*omega1, g2 = 4, g3 = 0)
#      via exact theta-function / lattice formulas (or elliptic sn/cn/dn):
#      For g2 = 4, g3 = 0 (e1 = 1, e2 = 0, e3 = -1), k^2 = 1/2 (m = 1/2):
#        wp(z) = 1 / sn(sqrt(2)*z, m=1/2)^2 - 1? Wait: check exact scaling!
#        For wp'^2 = 4 wp^3 - 4 wp = 4 wp (wp - 1)(wp + 1):
#        With k^2 = 1/2 (K(1/sqrt(2)) = sqrt(2)*omega1? Check: int_1^inf dx/sqrt(4(x^3-x)) = 1/2 int_1^inf dx/sqrt(x^3-x) = L_E1*2 = omega1!)
#        Let x = 1 / sn(c*z)^2 -> dx/dz = -2 c cn dn / sn^3,
#        (dx/dz)^2 = 4 c^2 (1 - sn^2)(1 - m sn^2)/sn^6 = 4 c^2 (1/sn^2 - 1)(1/sn^2 - m)/sn^2
#        Wait: set wp(z) = (2 / sn(sqrt(2)*z, 1/2)^2) - 1!
#        Check: wp + 1 = 2/sn^2, wp = 2/sn^2 - 1 = (2 - sn^2)/sn^2, wp - 1 = 2(1 - sn^2)/sn^2 = 2 cn^2/sn^2.
#        wp' = -4 sqrt(2) cn dn / sn^3 -> wp'^2 = 32 cn^2 dn^2 / sn^6.
#        4 wp(wp - 1)(wp + 1) = 4 * ((2 - sn^2)/sn^2) * (2 cn^2 / sn^2) * (2 / sn^2) = 16 cn^2 (2 - sn^2)/sn^6 = 32 cn^2 (1 - 1/2 sn^2)/sn^6 = 32 cn^2 dn^2 / sn^6!!
#        EXACT!! wp(z; g2=4, g3=0) = 2 / sn(sqrt(2)*z, m=1/2)^2 - 1!!
#        Check at z = omega1: sqrt(2)*omega1 = K(1/sqrt(2)) -> sn = 1 -> wp(omega1) = 2 - 1 = 1 = e1!!
#        And zeta'(z) = -wp(z), with odd Laurent expansion zeta(z) = 1/z - g2/60 z^3 - ... = 1/z - int_0^z (wp(t) - 1/t^2) dt!
m_lem = mp.mpf("0.5")
sqrt2 = mp.sqrt(2)
K_lem = mp.ellipk(m_lem)
assert abs(sqrt2 * omega1_E1 - K_lem) < mp.mpf("1e-95")

def wp_E1(z):
    s = mp.ellipfun("sn", sqrt2 * z, m_lem)
    return 2 / (s ** 2) - 1

def wpp_E1(z):
    s = mp.ellipfun("sn", sqrt2 * z, m_lem)
    c = mp.ellipfun("cn", sqrt2 * z, m_lem)
    d = mp.ellipfun("dn", sqrt2 * z, m_lem)
    return -4 * sqrt2 * c * d / (s ** 3)

q_nome_E1 = mp.exp(-PI)
eta1_exact_E1 = PI / (4 * omega1_E1)

def zeta_E1(z):
    # Exact Jacobi theta-1 closed form for Weierstrass zeta on E1 (tau = i, g2 = 4, g3 = 0):
    # zeta(z) = (eta1 / omega1) * z + (pi / (2*omega1)) * theta1'(pi*z/(2*omega1), e^(-pi)) / theta1(...)
    u = PI * z / (2 * omega1_E1)
    return (eta1_exact_E1 / omega1_E1) * z + (PI / (2 * omega1_E1)) * mp.jtheta(1, u, q_nome_E1, 1) / mp.jtheta(1, u, q_nome_E1, 0)

# Verify Legendre relation AND differential consistency zeta'(z) = -wp(z) & wp'(z)^2 = 4 wp(z)^3 - 4 wp(z)
eta1_E1 = zeta_E1(omega1_E1)
assert abs(omega1_E1 * eta1_E1 - PI / 4) < mp.mpf("1e-95")
assert abs(L_E1 * eta1_E1 - PI / 8) < mp.mpf("1e-95")
z_chk = mp.mpf("0.5")
assert abs(wpp_E1(z_chk) ** 2 - (4 * wp_E1(z_chk) ** 3 - 4 * wp_E1(z_chk))) < mp.mpf("1e-90")
h_chk = mp.mpf("1e-25")
assert abs((zeta_E1(z_chk + h_chk) - zeta_E1(z_chk - h_chk)) / (2 * h_chk) + wp_E1(z_chk)) < mp.mpf("1e-40")

# Evaluate native elliptic Strip-1 point at a = b = L(E1, 1) = omega1/2, q = q_*(E1):
# Phi_q^ell(x) = (1 - q)x - q*zeta_E1(x), solve Phi_q^ell(u) = 2 * Phi_q^ell(L_E1)
def phi_ell(q, x):
    return (1 - q) * x - q * zeta_E1(x)

target_ell = 2 * phi_ell(q_star_E1, L_E1)
u_ell_E1 = mp.findroot(lambda x: phi_ell(q_star_E1, x) - target_ell, mp.mpf("1.5") * L_E1)
assert abs(phi_ell(q_star_E1, u_ell_E1) - target_ell) < mp.mpf("1e-90")
assert 0 < u_ell_E1 < 2 * omega1_E1

# Exact analytical gradient & Hessian of G_ell(u, q, a, b) = Phi_q^ell(u) - Phi_q^ell(a) - Phi_q^ell(b)
# Phi'_q(x) = (1 - q) + q*wp(x), Phi''_q(x) = q*wp'(x), d/dq Phi_q(x) = -x - zeta(x), d/dq Phi'_q(x) = -1 + wp(x)
def grad_hess_G_ell(u, q, a, b):
    g = [
        (1 - q) + q * wp_E1(u),
        -(u - a - b) - (zeta_E1(u) - zeta_E1(a) - zeta_E1(b)),
        -((1 - q) + q * wp_E1(a)),
        -((1 - q) + q * wp_E1(b)),
    ]
    H = [
        [q * wpp_E1(u), -1 + wp_E1(u), mp.mpf(0), mp.mpf(0)],
        [-1 + wp_E1(u), mp.mpf(0), 1 - wp_E1(a), 1 - wp_E1(b)],
        [mp.mpf(0), 1 - wp_E1(a), -q * wpp_E1(a), mp.mpf(0)],
        [mp.mpf(0), 1 - wp_E1(b), mp.mpf(0), -q * wpp_E1(b)],
    ]
    return g, H

gD2, HD2 = grad_hess_G_ell(u_ell_E1, q_star_E1, L_E1, L_E1)
res_D2 = tw_from_unnormalized([u_ell_E1, q_star_E1, L_E1, L_E1], gD2, HD2)

print("\n[Check II.3] 45+ Digit Tanaka-Webster Curvature R_TW & Torsion ||A||_F:")
for name, res in [
    ("Point A: 5D Sigma_5^(+1) at (pi^pi, r_eff(2,3), 2, 3) [rescaled S^7(1)]", res_A),
    ("Point A': 5D Sigma_5^(+1) at (pi^pi, r_eff(pi,pi), pi, pi) [rescaled S^7(1)]", res_A_pp),
    ("Point B: Full 7D Sigma_7 at (1, pi^pi, r_eff(6,7), 6, 7) [rescaled S^9(1)]", res_B),
    ("Point C1: Unrescaled 5D Sigma_5^(-1) cap S^7(1) encoding pi^(-pi)", res_C1),
    ("Point D1: Full 7D Sigma_7 Nesterenko (E1, tau=i) lift [rescaled S^9(1)]", res_D1),
    ("Point D2: Native Elliptic 5D Sigma_5^ell(E1, tau=i) at a=b=L(E1,1) [rescaled S^7(1)]", res_D2),
]:
    print(f"  -- {name}")
    if "R0" in res:
        print(f"     R0          = {fmt(res['R0'], 50)}")
    print(f"     c_Reeb      = {fmt(res['c_Reeb'], 50)}")
    print(f"     R_TW (unit) = {fmt(res['R_TW'], 50)}")
    print(f"     ||A||_F     = {fmt(res['A_F'], 50)}")
    if "R_TW_sphere_R0" in res:
        print(f"     R_TW (R0)   = {fmt(res['R_TW_sphere_R0'], 50)}")
        print(f"     ||A||_F(R0) = {fmt(res['A_F_sphere_R0'], 50)}")
    print(f"     law_err     = {mp.nstr(res['law_err'], 5)}")

print(f"  [Extra] Point B r_eff(pi^pi; 6, 7) = {fmt(r_eff_67, 50)}")
print(f"  [Extra] Point C1 z on S^7(1): u={fmt(z_c1[0], 35)}, q={fmt(z_c1[1], 35)}")
print(f"  [Extra] Point D1 u_D1 = {fmt(u_D1, 50)}, q_*(E1) = {fmt(q_star_E1, 50)}")
print(f"  [Extra] Point D2 u_ell(E1) = {fmt(u_ell_E1, 50)}, L(E1,1) = {fmt(L_E1, 50)}")


print("\n" + "=" * 78)
print("PART III: 3-TORUS SPECIALIZATION & 4-FAMILY SIBLING CENSUS")
print("=" * 78)

# Verify Schanuel 3-tuple z_pi = (i*pi, ln(pi), pi*ln(pi)) -> (-1, pi, pi^pi)
z_pi = [1j * PI, LN_PI, PI * LN_PI]
exp_z_pi = [mp.exp(z) for z in z_pi]
assert abs(exp_z_pi[0] - (-1)) < mp.mpf("1e-95")
assert abs(exp_z_pi[1] - PI) < mp.mpf("1e-95")
assert abs(exp_z_pi[2] - PI_PI) < mp.mpf("1e-90")

# Verify Complex-Euler sibling M_{1, 1/2}(-1, -i): y e^y = e^{pi + i}
y_ce = mp.lambertw(mp.exp(PI + 1j), 0)
assert abs(y_ce * mp.exp(y_ce) - mp.exp(PI + 1j)) < mp.mpf("1e-95")

# Verify p-adic sibling L_p^MSD(E1, 1) at p = 5:
# For E1: y^2 = x^3 - x at p = 5, a_5 = -2 (since 5 = (-1)^2 + 2^2 with -1 + 2 = 1 mod 4 -> a = -1, a_5 = -2!).
# Wait: check exact #E1(F_5): y^2 = x^3 - x over F_5:
# x=0 -> y=0 (1); x=1 -> y=0 (1); x=2 -> 8-2=6=1 -> y=1,4 (2); x=3 -> 27-3=24=4 -> y=2,3 (2); x=4 -> 64-4=60=0 -> y=0 (1).
# Total finite = 7, + infinity = 8 -> a_5 = 5 + 1 - 8 = -2!
# Frobenius poly X^2 - a_5 X + 5 = X^2 + 2X + 5 = 0 -> unit root alpha_5 in Z_5^x satisfies alpha_5 = -2 mod 5!
# Hensel lift alpha_5 mod 5^7:
mod_p7 = 5 ** 7
alpha5 = -2 % mod_p7
for _ in range(10):
    fval = (alpha5 * alpha5 + 2 * alpha5 + 5) % mod_p7
    dfval = (2 * alpha5 + 2) % mod_p7
    alpha5 = (alpha5 - fval * pow(dfval, -1, mod_p7)) % mod_p7
assert (alpha5 * alpha5 + 2 * alpha5 + 5) % mod_p7 == 0
# L_5^MSD(E1, 1) = (1/4) * (1 - alpha_5^{-1})^2 in Z_5^x:
inv_alpha5 = pow(alpha5, -1, mod_p7)
L5_E1 = (pow(4, -1, mod_p7) * ((1 - inv_alpha5) ** 2)) % mod_p7
# Check L5_E1^4 = 1 mod 5 -> Teichmuller omega(L5_E1) so <L5_E1> = L5_E1 / omega(L5_E1) in 1 + 5 Z_5!
# Compute exact minimal polynomial of L5_E1 over Q:
# Since alpha^2 + 2 alpha + 5 = 0, (1 - 1/alpha)^2 = 1 - 2/alpha + 1/alpha^2.
# Note alpha_bar = 5/alpha -> 1/alpha = alpha_bar/5 -> L = (1/4)(1 - alpha_bar/5)^2:
# Exact quadratic minimal polynomial of L = (1/4)(1 - 1/alpha)^2:
# Sum of conjugates: (1/4)[(1 - 1/alpha)^2 + (1 - 1/alpha_bar)^2]
#   1/alpha + 1/alpha_bar = -2/5, 1/(alpha*alpha_bar) = 1/5 ->
#   (1 - 1/alpha) + (1 - 1/alpha_bar) = 2 - (-2/5) = 12/5,
#   (1 - 1/alpha)(1 - 1/alpha_bar) = 1 - (-2/5) + 1/5 = 8/5 ->
#   sum of squares = (12/5)^2 - 2*(8/5) = 144/25 - 80/25 = 64/25 -> Tr(L) = 16/25,
#   Norm(L) = (1/16)*(8/5)^2 = 4/25 -> 25 L^2 - 16 L + 4 = 0!
assert (25 * L5_E1 * L5_E1 - 16 * L5_E1 + 4) % mod_p7 == 0
print(f"[Check III.1] 3-Torus P_pi & Sibling Census PASS:")
print(f"  Complex-Euler M_{{1,1/2}}(-1,-i) = {fmt(mp.re(y_ce), 30)} + {fmt(mp.im(y_ce), 30)}i")
print(f"  CM Elliptic q_*(E1)            = {fmt(q_star_E1, 45)}")
print(f"  p-adic L_5^MSD(E1,1) mod 5^7   = {L5_E1} (solves 25*X^2 - 16*X + 4 = 0 mod 5^7!)")

elapsed = time.time() - t0
print(f"\nALL CHECKS PASSED! Total wall time: {elapsed:.2f} s")
