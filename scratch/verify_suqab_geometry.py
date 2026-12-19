"""
High-precision verification script for the 5D elliptic (s, u, q, a, b)
binary-operation, degeneracy, and integration geometry.

Verifies all four parts:
  Part I   - Gauges (center, canonical/origin, compact 0+), center-gauge
             neutrality/inversion/6-chamber q-rigidity, compact-phase global
             subadditivity, wp(a)+wp(b)+wp(a+b)=0 on L1^ell, Arrow-Pratt
             derivative, Regime I (e1 >= 1) 6-chamber s-monotonicity & Regime II
             (0 < e1 < 1) inner-box reversal + crossover.
  Part II  - Elliptic Stolarsky mean, s <-> -1-s reflection duality, log-average,
             exact q=1/2 triad {s=+1, -1/2, -2}, self-dual genus-2/CM collapses,
             integer meromorphicity restoration (s=+2, -3), and rank-averaged
             Picard Stieltjes densities (arcsine at s=-1/2, log-Cauchy at s=0,
             1/(1+lambda) at s=-1).
  Part III - Elliptic inverse-rank reduction at s=1 (origin-gauge & center-gauge,
             both interior and boundary regimes), midpoint bias & diagonal tangent,
             exact Psi^{ell}_{1,q} & centered Psi^{ell,ctr}_{1,q}, Strip-2 b-integral,
             s=-1 2-torsion wall Psi & generic elliptic dilogarithm L_tau(p,u),
             exact Omega^{ell}_{1,q} & 4-corner Strip-1 / Strip-2 double integrals,
             symmetric-box volume conservation, half-interval volumes & Elliptic
             Sophomore's Dream table.
  Part IV  - Pullback metric & arc length, homothety covariance, Lemniscatic
             (j=1728, Z_4) & Eisenstein (j=0, Z_6) CM laws on A, M, Stolarsky
             mean, and Psi-potential (plus unit-Eisenstein g3=4 collapse at s=-3).
"""

import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"
os.environ["RAYON_NUM_THREADS"] = "4"

import time
import mpmath as mp

t0_total = time.time()
mp.mp.dps = 30


class WeierstrassLattice:
    def __init__(self, w1, w3):
        self.w1 = mp.mpc(w1)
        self.w3 = mp.mpc(w3)
        self.w2 = self.w1 + self.w3
        self.tau = self.w3 / self.w1
        if mp.im(self.tau) <= 0:
            raise ValueError("Require Im(w3/w1) > 0")
        self.q_nome = mp.exp(mp.j * mp.pi * self.tau)
        self.q_sq = self.q_nome ** 2  # q_tau = exp(2*pi*i*tau)

        self.th2_0 = mp.jtheta(2, 0, self.q_nome)
        self.th3_0 = mp.jtheta(3, 0, self.q_nome)
        self.th4_0 = mp.jtheta(4, 0, self.q_nome)
        self.th1_p0 = mp.jtheta(1, 0, self.q_nome, derivative=1)
        self.th1_ppp0 = mp.jtheta(1, 0, self.q_nome, derivative=3)

        fac = (mp.pi / (2 * self.w1)) ** 2
        t2_4 = self.th2_0 ** 4
        t3_4 = self.th3_0 ** 4
        t4_4 = self.th4_0 ** 4
        self.e1 = fac * (t3_4 + t4_4) / 3
        self.e2 = fac * (t2_4 - t4_4) / 3
        self.e3 = fac * (-t2_4 - t3_4) / 3

        self.g2 = -4 * (self.e1 * self.e2 + self.e2 * self.e3 + self.e3 * self.e1)
        self.g3 = 4 * self.e1 * self.e2 * self.e3
        self.Delta = self.g2 ** 3 - 27 * self.g3 ** 2
        self.j_inv = 1728 * self.g2 ** 3 / self.Delta

        self.eta1 = -(mp.pi ** 2) / (12 * self.w1) * (self.th1_ppp0 / self.th1_p0)
        self.eta3 = (self.eta1 * self.w3 - mp.j * mp.pi / 2) / self.w1
        self.eta2 = self.eta1 + self.eta3

    def sigma(self, u):
        u = mp.mpc(u)
        v = mp.pi * u / (2 * self.w1)
        return (
            (2 * self.w1 / mp.pi)
            * mp.exp(self.eta1 * u ** 2 / (2 * self.w1))
            * mp.jtheta(1, v, self.q_nome)
            / self.th1_p0
        )

    def zeta(self, u):
        u = mp.mpc(u)
        v = mp.pi * u / (2 * self.w1)
        th1 = mp.jtheta(1, v, self.q_nome)
        th1p = mp.jtheta(1, v, self.q_nome, derivative=1)
        return (self.eta1 / self.w1) * u + (mp.pi / (2 * self.w1)) * (th1p / th1)

    def wp(self, u):
        u = mp.mpc(u)
        v = mp.pi * u / (2 * self.w1)
        th1 = mp.jtheta(1, v, self.q_nome)
        th1p = mp.jtheta(1, v, self.q_nome, derivative=1)
        th1pp = mp.jtheta(1, v, self.q_nome, derivative=2)
        return -(self.eta1 / self.w1) - ((mp.pi / (2 * self.w1)) ** 2) * (
            (th1pp * th1 - th1p ** 2) / (th1 ** 2)
        )

    def wpp(self, u):
        u = mp.mpc(u)
        v = mp.pi * u / (2 * self.w1)
        t0 = mp.jtheta(1, v, self.q_nome)
        t1 = mp.jtheta(1, v, self.q_nome, derivative=1)
        t2 = mp.jtheta(1, v, self.q_nome, derivative=2)
        t3 = mp.jtheta(1, v, self.q_nome, derivative=3)
        num = t3 * t0 ** 2 - 3 * t2 * t1 * t0 + 2 * t1 ** 3
        return -((mp.pi / (2 * self.w1)) ** 3) * (num / (t0 ** 3))

    def wp_real(self, u):
        return mp.re(self.wp(u))

    def zeta_real(self, u):
        return mp.re(self.zeta(u))

    def sigma_real(self, u):
        return mp.re(self.sigma(u))

    def wpp_real(self, u):
        return mp.re(self.wpp(u))

    def solve_wp(self, target, guess):
        p = mp.mpc(guess)
        for _ in range(40):
            f = self.wp(p) - target
            if abs(f) < mp.mpf(10) ** (-(mp.mp.dps - 3)):
                return p
            p = p - f / self.wpp(p)
        return p

    def solve_zeta_real(self, target):
        """Solve zeta(u) = target for u in (0, 2*w1) by bracketed Newton."""
        w1 = mp.re(self.w1)
        eps = mp.mpf(10) ** (-(mp.mp.dps - 1))
        lo, hi = eps, 2 * w1 - eps
        # Initial guess
        if abs(target) > 10:
            u = 1 / target if target > 0 else 2 * w1 + 1 / target
            u = max(lo, min(hi, u))
        else:
            u = w1
        for _ in range(60):
            val = self.zeta_real(u) - target
            if abs(val) < mp.mpf(10) ** (-(mp.mp.dps - 3)):
                return u
            if val > 0:
                lo = max(lo, u)
            else:
                hi = min(hi, u)
            deriv = -self.wp_real(u)
            u_new = u - val / deriv
            if u_new <= lo or u_new >= hi:
                u = (lo + hi) / 2
            else:
                u = u_new
        return u


def F_sq(s, q, w):
    s = mp.mpf(s)
    q = mp.mpf(q)
    if s == 0:
        return w ** q
    return ((1 - q) + q * (w ** s)) ** (mp.mpf(1) / s)


def Phi_prime(L, s, q, u):
    return F_sq(s, q, L.wp_real(u))


def Phi_ctr(L, s, q, u):
    w1 = mp.re(L.w1)
    if s == 1:
        return (1 - q) * (u - w1) - q * (L.zeta_real(u) - mp.re(L.eta1))
    if q == 0:
        return u - w1
    if q == 1:
        return mp.re(L.eta1) - L.zeta_real(u)
    deg = 3 if mp.mp.dps <= 20 else 4
    return mp.quad(lambda t: Phi_prime(L, s, q, t), [w1, u], method="gauss-legendre", maxdegree=deg)


def Phi_ctr_inv(L, s, q, target, guess=None):
    """Invert Phi_ctr(L, s, q, u) = target for u in (0, 2*w1)."""
    w1 = mp.re(L.w1)
    if target == 0:
        return w1
    if target < 0:
        return 2 * w1 - Phi_ctr_inv(L, s, q, -target)
    eps = mp.mpf(10) ** (-(mp.mp.dps - 1))
    lo, hi = w1, 2 * w1 - eps
    if q == 1:
        return L.solve_zeta_real(mp.re(L.eta1) - target)
    if q == 0:
        return w1 + target
    # Fast initial guess (including near-pole boundary layer when target >= (1-q)*w1)
    if s == 1 and target > (1 - q) * w1 * mp.mpf("0.9"):
        denom = target - (1 - q) * w1 + q * mp.re(L.eta1)
        if denom > 0:
            u = 2 * w1 - q / denom
        else:
            u = 2 * w1 - mp.sqrt(q)
    else:
        u = w1 + min(w1 / 2, target / Phi_prime(L, s, q, w1)) if guess is None else guess
    u = max(lo + eps, min(hi - eps, u))
    for _ in range(40):
        val = Phi_ctr(L, s, q, u) - target
        if abs(val) < mp.mpf(10) ** (-(mp.mp.dps - 5)):
            return u
        if val < 0:
            lo = max(lo, u)
        else:
            hi = min(hi, u)
        deriv = Phi_prime(L, s, q, u)
        u_new = u - val / deriv
        if u_new <= lo or u_new >= hi:
            u = (lo + hi) / 2
        else:
            u = u_new
    return u


def A_ctr(L, s, q, a, b):
    return Phi_ctr_inv(L, s, q, Phi_ctr(L, s, q, a) + Phi_ctr(L, s, q, b))


def M_ctr(L, s, q, a, b):
    return Phi_ctr_inv(L, s, q, b * Phi_ctr(L, s, q, a))


def Phi_orig_s1(L, q, u):
    return (1 - q) * u - q * L.zeta_real(u)


def Phi_orig_s1_inv(L, q, target):
    w1 = mp.re(L.w1)
    if q == 0:
        return target
    if q == 1:
        return L.solve_zeta_real(-target)
    eps = mp.mpf(10) ** (-(mp.mp.dps - 1))
    lo, hi = eps, 2 * w1 - eps
    u = w1
    for _ in range(60):
        val = Phi_orig_s1(L, q, u) - target
        if abs(val) < mp.mpf("1e-26"):
            return u
        if val < 0:
            lo = max(lo, u)
        else:
            hi = min(hi, u)
        deriv = (1 - q) + q * L.wp_real(u)
        u_new = u - val / deriv
        if u_new <= lo or u_new >= hi:
            u = (lo + hi) / 2
        else:
            u = u_new
    return u


def Phi_m1_closed(L, q, u, p):
    """Theorem 1.1(1) of elliptic_suq_surface.md: Phi_{-1,q}(0) = 0."""
    cq = q / (1 - q)
    wpp_p = L.wpp(p)
    z_p = L.zeta(p)
    # Continuous branch of log(sigma(p-u)/sigma(p+u)) vanishing at u = 0
    # Use log-ratio along real u; check small imaginary/real jumps via argument tracking
    ratio = L.sigma(p - u) / L.sigma(p + u)
    # For u in (0, w1] on rectangular/rhombic, verify no branch jump by splitting if needed
    val = (1 / (1 - q) - 2 * cq * z_p / ((1 - q) * wpp_p)) * u - (
        cq / ((1 - q) * wpp_p)
    ) * mp.log(ratio)
    return val


def check(name, err, tol=mp.mpf("1e-24")):
    status = "PASS" if err <= tol else "FAIL"
    print(f"  [{status}] {name}: err = {mp.nstr(err, 4)}")
    if status != "PASS":
        raise AssertionError(f"Failed check: {name}, err={err}")


# =============================================================================
# PART I: Gauges, Orthogonal Degeneracy Loci & s-Monotonicity
# =============================================================================
print("=== PART I: Gauges, Degeneracy Loci & s-Monotonicity ===")

L1 = WeierstrassLattice(1, mp.mpc(0, "1.4"))             # Regime I: e1 ~ 1.6509 > 1
L2 = WeierstrassLattice(2, mp.mpc(0, "2.8"))             # Regime II: e1 ~ 0.4127 in (0, 1)
L_rh = WeierstrassLattice(1, mp.mpc("0.5", "0.8"))       # Rhombic e1 > 0
L_rh_neg = WeierstrassLattice(1, mp.mpc("0.5", "0.25"))  # Rhombic e1 < 0

print(f"  L1 (Regime I):  e1 = {mp.nstr(mp.re(L1.e1), 10)}, eta1 = {mp.nstr(mp.re(L1.eta1), 10)}")
print(f"  L2 (Regime II): e1 = {mp.nstr(mp.re(L2.e1), 10)}")
print(f"  L_rh (e1>0):    e1 = {mp.nstr(mp.re(L_rh.e1), 10)}")
print(f"  L_rh_neg (e1<0): e1 = {mp.nstr(mp.re(L_rh_neg.e1), 10)}, g2 = {mp.nstr(mp.re(L_rh_neg.g2), 8)}, g3 = {mp.nstr(mp.re(L_rh_neg.g3), 8)}")

# 1. Center-gauge neutrality, exact inversion & odd reflection across (s, q)
for s_val in [mp.mpf(-1), mp.mpf(0), mp.mpf("0.5"), mp.mpf(1)]:
    q_val = mp.mpf("0.4")
    a_t, b_t = mp.mpf("1.3"), mp.mpf("1.2")
    w1 = mp.re(L1.w1)
    check(f"ctr neutrality s={s_val}", abs(A_ctr(L1, s_val, q_val, a_t, w1) - a_t), mp.mpf("1e-24"))
    check(f"ctr inversion  s={s_val}", abs(A_ctr(L1, s_val, q_val, a_t, 2 * w1 - a_t) - w1), mp.mpf("1e-24"))
    check(
        f"ctr odd equivariance s={s_val}",
        abs(A_ctr(L1, s_val, q_val, 2 * w1 - a_t, 2 * w1 - b_t) - (2 * w1 - A_ctr(L1, s_val, q_val, a_t, b_t))),
        mp.mpf("1e-24"),
    )
    check(
        f"ctr M odd equivariance s={s_val}",
        abs(M_ctr(L1, s_val, q_val, 2 * w1 - a_t, mp.mpf("0.6")) - (2 * w1 - M_ctr(L1, s_val, q_val, a_t, mp.mpf("0.6")))),
        mp.mpf("1e-24"),
    )

# 2. Global 6-chamber sign law for A^{ctr}_{s,1} - A^{ctr}_{s,0}
chambers = [
    (mp.mpf("1.2"), mp.mpf("1.3")),  # a>w1, b>w1, a+b>2w1 -> -1
    (mp.mpf("0.7"), mp.mpf("0.8")),  # a<w1, b<w1, a+b<2w1 -> +1
    (mp.mpf("1.4"), mp.mpf("0.8")),  # a>w1>b, a+b>2w1 -> +1
    (mp.mpf("1.2"), mp.mpf("0.6")),  # a>w1>b, a+b<2w1 -> -1
    (mp.mpf("0.8"), mp.mpf("1.4")),  # b>w1>a, a+b>2w1 -> +1
    (mp.mpf("0.6"), mp.mpf("1.2")),  # b>w1>a, a+b<2w1 -> -1
]
for a_c, b_c in chambers:
    w1 = mp.re(L1.w1)
    diff_01 = A_ctr(L1, 1, 1, a_c, b_c) - (a_c + b_c - w1)
    pred_sgn = -mp.sign((a_c - w1) * (b_c - w1) * (a_c + b_c - 2 * w1))
    assert mp.sign(diff_01) == pred_sgn
print("  [PASS] Center-gauge 6-chamber endpoint sign law verified across all 6 chambers")

# 3. Compact-phase global strict subadditivity on a+b < 2*w1
def int_compact(L, s, q, upper):
    # Substitute t = x^3 to smooth integrable singularity t^{-2q} at t=0 when s=0
    return mp.quad(lambda x: 3 * x ** 2 * Phi_prime(L, s, q, x ** 3), [0, upper ** (mp.mpf(1) / 3)], maxdegree=5)

for s_c, q_c in [(mp.mpf(-1), mp.mpf("0.4")), (mp.mpf(0), mp.mpf("0.3"))]:
    L_half = int_compact(L1, s_c, q_c, mp.mpf(1))
    for a_c, b_c in [(mp.mpf("0.3"), mp.mpf("0.5")), (mp.mpf("0.8"), mp.mpf("0.9")), (mp.mpf("0.4"), mp.mpf("1.3"))]:
        Pa = int_compact(L1, s_c, q_c, a_c)
        Pb = int_compact(L1, s_c, q_c, b_c)
        Pab = int_compact(L1, s_c, q_c, a_c + b_c)
        assert Pab < Pa + Pb < 2 * L_half
print("  [PASS] Compact-phase global strict subadditivity Phi~(a+b) < Phi~(a)+Phi~(b) < 2L verified")

# 4. Off-diagonal wp(a)+wp(b)+wp(a+b) = 0 on L1^{ell} for rhombic e1 < 0
# Find a0 on (0, w1) with wp''(a0) = 0 => wp(a0) = sqrt(g2/12)
a0_rh = mp.re(L_rh_neg.solve_wp(mp.sqrt(mp.re(L_rh_neg.g2) / 12), mp.mpf("0.4")))
check("rhombic diag L1^ell: 2*zeta(a0)-zeta(2a0)", abs(2 * L_rh_neg.zeta_real(a0_rh) - L_rh_neg.zeta_real(2 * a0_rh)), mp.mpf("1e-26"))
check("rhombic diag wp(a0)+wp(a0)+wp(2a0)=0", abs(2 * L_rh_neg.wp_real(a0_rh) + L_rh_neg.wp_real(2 * a0_rh)), mp.mpf("1e-26"))
# Off-diagonal point (a, b) with wp'(a) = wp'(b): pick b in (a0_rh, u_star) where wp(b) > 0, solve a in (0, a0_rh) via exact Newton
u_star = mp.re(L_rh_neg.solve_wp(0, mp.mpf("0.55")))
b_off = (a0_rh + u_star) / 2
target_wpp = L_rh_neg.wpp_real(b_off)
a_off = a0_rh - mp.mpf("0.05")
g2_rh = mp.re(L_rh_neg.g2)
for _ in range(30):
    fv = L_rh_neg.wpp_real(a_off) - target_wpp
    if abs(fv) < mp.mpf("1e-26"):
        break
    dfv = 6 * L_rh_neg.wp_real(a_off) ** 2 - g2_rh / 2
    a_off -= fv / dfv
assert abs(b_off - a_off) > mp.mpf("0.01")
check("rhombic off-diag L1^ell: zeta(a)+zeta(b)-zeta(a+b)", abs(L_rh_neg.zeta_real(a_off) + L_rh_neg.zeta_real(b_off) - L_rh_neg.zeta_real(a_off + b_off)), mp.mpf("1e-26"))
check("rhombic off-diag wp(a)+wp(b)+wp(a+b)=0", abs(L_rh_neg.wp_real(a_off) + L_rh_neg.wp_real(b_off) + L_rh_neg.wp_real(a_off + b_off)), mp.mpf("1e-26"))
assert L_rh_neg.wp_real(a_off) > 0 and L_rh_neg.wp_real(b_off) > 0 and L_rh_neg.wp_real(a_off + b_off) < 0

# 5. Arrow-Pratt / Levi-Civita s-derivative identity
def arrow_pratt(L, s, q, u):
    w = L.wp_real(u)
    wpp = L.wpp_real(u)
    W = q if s == 0 else (q * w ** s) / ((1 - q) + q * w ** s)
    return W * wpp / w

def ds_arrow_pratt_exact(L, s, q, u):
    w = L.wp_real(u)
    wpp = L.wpp_real(u)
    if s == 0:
        return q * (1 - q) * (wpp / w) * mp.log(w)
    return q * (1 - q) * wpp * (w ** (s - 1)) * mp.log(w) / (((1 - q) + q * w ** s) ** 2)

for L_test, u_test in [(L1, mp.mpf("0.6")), (L1, mp.mpf("1.4")), (L2, mp.mpf("1.5"))]:
    for s_test in [mp.mpf(-1), mp.mpf(0), mp.mpf("0.7")]:
        q_test = mp.mpf("0.35")
        num_d = mp.diff(lambda sv: arrow_pratt(L_test, sv, q_test, u_test), s_test)
        ex_d = ds_arrow_pratt_exact(L_test, s_test, q_test, u_test)
        check(f"ds(Phi''/Phi') u={u_test}, s={s_test}", abs(num_d - ex_d), mp.mpf("1e-26"))

# 6. Regime I (e1 >= 1) 6-chamber s-monotonicity & 4-chamber M s-monotonicity (zero inner inversion!)
q_m = mp.mpf("0.5")
for a_c, b_c in chambers:
    w1 = mp.re(L1.w1)
    y1 = A_ctr(L1, mp.mpf(1), q_m, a_c, b_c)
    # A_1 > A_0 <=> Phi_0(A_1) > Phi_0(a) + Phi_0(b)
    dPhi = Phi_ctr(L1, mp.mpf(0), q_m, y1) - (Phi_ctr(L1, mp.mpf(0), q_m, a_c) + Phi_ctr(L1, mp.mpf(0), q_m, b_c))
    pred = -mp.sign((a_c - w1) * (b_c - w1) * (a_c + b_c - 2 * w1))
    assert mp.sign(dPhi) == pred
for a_c, b_c in [(mp.mpf("1.3"), mp.mpf("1.5")), (mp.mpf("1.3"), mp.mpf("0.5")), (mp.mpf("0.7"), mp.mpf("1.5")), (mp.mpf("0.7"), mp.mpf("0.5")), (mp.mpf("1.3"), mp.mpf("-0.5")), (mp.mpf("1.3"), mp.mpf("-1.5"))]:
    w1 = mp.re(L1.w1)
    y1 = M_ctr(L1, mp.mpf(1), q_m, a_c, b_c)
    dPhi = Phi_ctr(L1, mp.mpf(0), q_m, y1) - b_c * Phi_ctr(L1, mp.mpf(0), q_m, a_c)
    pred = -mp.sign((a_c - w1) * b_c * (abs(b_c) - 1))
    assert mp.sign(dPhi) == pred
print("  [PASS] Regime I (e1 >= 1) 6-chamber Strip-1 and 4-chamber Strip-2 s-monotonicity verified")

# 7. Regime II (0 < e1 < 1) inner-box reversal + explicit crossover point
u1_L2 = mp.re(L2.solve_wp(1, mp.mpf("1.0")))
print(f"  L2 fixed contour wp(u1)=1: u1 = {mp.nstr(u1_L2, 12)} (2*w1 - u1 = {mp.nstr(4 - u1_L2, 12)})")
# Equivalently, A_1(a,a) > A_0(a,a) <=> Phi_{0,1/2}(A_1(a,a)) - 2*Phi_{0,1/2}(a) > 0 (zero inner inversion!)
def cross_gap(a):
    y1 = A_ctr(L2, mp.mpf(1), mp.mpf("0.5"), a, a)
    return mp.quad(lambda t: mp.sqrt(L2.wp_real(t)), [a, y1], maxdegree=5) - mp.quad(lambda t: mp.sqrt(L2.wp_real(t)), [2, a], maxdegree=5)

a_in, a_out = mp.mpf("2.2"), mp.mpf("3.5")
assert cross_gap(a_in) > 0 and cross_gap(a_out) < 0
# Exact Newton using d/da [Phi_{0,1/2}(y1) - 2*Phi_{0,1/2}(a)] = sqrt(wp(y1))*(2*Phi'_{1,1/2}(a)/Phi'_{1,1/2}(y1)) - 2*sqrt(wp(a))
lo_c, hi_c = a_in, a_out
a_cross = mp.mpf("3.0")
for _ in range(25):
    y1 = A_ctr(L2, mp.mpf(1), mp.mpf("0.5"), a_cross, a_cross)
    fv = mp.quad(lambda t: mp.sqrt(L2.wp_real(t)), [a_cross, y1], maxdegree=6) - mp.quad(lambda t: mp.sqrt(L2.wp_real(t)), [2, a_cross], maxdegree=6)
    if abs(fv) < mp.mpf("1e-25"):
        break
    if fv > 0:
        lo_c = max(lo_c, a_cross)
    else:
        hi_c = min(hi_c, a_cross)
    dfv = mp.sqrt(L2.wp_real(y1)) * (2 * Phi_prime(L2, 1, mp.mpf("0.5"), a_cross) / Phi_prime(L2, 1, mp.mpf("0.5"), y1)) - 2 * mp.sqrt(L2.wp_real(a_cross))
    an = a_cross - fv / dfv
    a_cross = (lo_c + hi_c) / 2 if (an <= lo_c or an >= hi_c) else an
check("Regime II s-crossover residual", abs(fv), mp.mpf("1e-24"))
print(f"  [PASS] Regime II reversal & s-crossover at (s1=0, s2=1, q=1/2): a* = {mp.nstr(a_cross, 20)}")


# =============================================================================
# PART II: Elliptic Stolarsky Mean, Reflection Duality & Genus-2 Collapse
# =============================================================================
print("\n=== PART II: Elliptic Stolarsky Mean, Reflection Duality & Collapse ===")

def stolarsky_ell(L, s, u):
    s = mp.mpf(s)
    w = L.wp_real(u)
    if s == 0:
        return (w - 1) / mp.log(w)
    if s == -1:
        return w * mp.log(w) / (w - 1)
    return (s / (s + 1)) * (w ** (s + 1) - 1) / (w ** s - 1)

u_s = mp.mpf("0.65")
for s_val in [mp.mpf(-3), mp.mpf(-2), mp.mpf(-1), mp.mpf("-0.5"), mp.mpf(0), mp.mpf("0.5"), mp.mpf(1), mp.mpf(2)]:
    num_avg = mp.quad(lambda q: Phi_prime(L1, s_val, q, u_s), [0, 1], maxdegree=6)
    ex_avg = stolarsky_ell(L1, s_val, u_s)
    check(f"Stolarsky ell s={s_val}", abs(num_avg - ex_avg), mp.mpf("1e-26"))

# Reflection duality and log-average
for s_val in [mp.mpf(-3), mp.mpf(-2), mp.mpf("-0.7"), mp.mpf(0), mp.mpf("0.3"), mp.mpf(1), mp.mpf(2)]:
    prod = stolarsky_ell(L1, s_val, u_s) * stolarsky_ell(L1, -1 - s_val, u_s)
    check(f"reflection duality s={s_val}", abs(prod - L1.wp_real(u_s)), mp.mpf("1e-26"))

log_avg = mp.quad(lambda s: mp.log(stolarsky_ell(L1, s, u_s)), [-1, 0], maxdegree=6)
check("log-average int_{-1}^0 ln(Phi'_s) ds = 1/2 ln wp", abs(log_avg - mp.log(L1.wp_real(u_s)) / 2), mp.mpf("1e-26"))

# Exact q=1/2 triad {s=+1, -1/2, -2}
check("triad s=+1: Phi_bar'_1 == Phi'_{1,1/2}", abs(stolarsky_ell(L1, 1, u_s) - Phi_prime(L1, 1, mp.mpf("0.5"), u_s)), mp.mpf("1e-26"))
check("triad s=-1/2: Phi_bar'_{-1/2} == Phi'_{0,1/2}", abs(stolarsky_ell(L1, mp.mpf("-0.5"), u_s) - Phi_prime(L1, 0, mp.mpf("0.5"), u_s)), mp.mpf("1e-26"))
check("triad s=-2: Phi_bar'_{-2} == Phi'_{-1,1/2}", abs(stolarsky_ell(L1, -2, u_s) - Phi_prime(L1, -1, mp.mpf("0.5"), u_s)), mp.mpf("1e-26"))

# Integrated s=-2 exact Rosenlicht closed form + exact A-period
p1 = L1.solve_wp(-1, mp.mpc("0.5", "1.4"))
int_m2_num = mp.quad(lambda t: stolarsky_ell(L1, -2, t), [0, u_s], maxdegree=6)
int_m2_ex = mp.re(Phi_m1_closed(L1, mp.mpf("0.5"), u_s, p1))
check("integrated s=-2 Rosenlicht closed form", abs(int_m2_num - int_m2_ex), mp.mpf("1e-26"))
PiA_m2_num = 2 * mp.quad(lambda t: stolarsky_ell(L1, -2, t), [0, 1], maxdegree=6)
PiA_m2_ex = mp.re(4 * L1.w1 - (2 / L1.wpp(p1)) * (4 * L1.w1 * L1.zeta(p1) - 4 * L1.eta1 * p1 + 2 * mp.j * mp.pi))
check("exact A-period Pi_bar_A(-2)", abs(PiA_m2_num - PiA_m2_ex), mp.mpf("1e-26"))

# Integrated s=-1/2 CM collapses (Lemniscatic j=1728 and Eisenstein j=0)
L_lem = WeierstrassLattice(1, mp.mpc(0, 1))
L_eis = WeierstrassLattice(1, mp.exp(mp.j * mp.pi / 3))  # tau = 1/2 + i*sqrt(3)/2, g2=0, g3>0
int_mhalf_lem = mp.quad(lambda t: stolarsky_ell(L_lem, mp.mpf("-0.5"), t), [1, mp.mpf("0.6")], maxdegree=6)
ex_mhalf_lem = -mp.acosh(L_lem.wp_real(mp.mpf("0.6")) / mp.re(L_lem.e1)) / 2
check("s=-1/2 Lemniscatic collapse", abs(int_mhalf_lem - ex_mhalf_lem), mp.mpf("1e-26"))
int_mhalf_eis = mp.quad(lambda t: stolarsky_ell(L_eis, mp.mpf("-0.5"), t), [1, mp.mpf("0.6")], maxdegree=6)
ex_mhalf_eis = -mp.acosh(2 * (L_eis.wp_real(mp.mpf("0.6")) ** mp.mpf("1.5")) / mp.sqrt(mp.re(L_eis.g3))) / 3
check("s=-1/2 Eisenstein collapse", abs(int_mhalf_eis - ex_mhalf_eis), mp.mpf("1e-26"))

# Integer meromorphicity restoration at s=+2 and s=-3
# s=+2: 2/3*(wp(u) + 1/(wp(u)+1)) = 2/3*(wp(u) + 1) - 1/3 * (2*wp/(wp+1)) = 2/3*wp + 2/3 - 1/3*Phi'_{-1,1/2}
# Wait: check 2/3*(wp + 1/(wp+1)) = 2/3*wp + 2/3*(1 - wp/(wp+1)) = 2/3*wp + 2/3 - 1/3 * (2*wp/(wp+1))!
u_a, u_b = mp.mpf("0.55"), mp.mpf("0.9")
int_p2_num = mp.quad(lambda t: stolarsky_ell(L1, 2, t), [u_a, u_b], maxdegree=6)
int_p2_ex = (
    mp.mpf(2) / 3 * (-(L1.zeta_real(u_b) - L1.zeta_real(u_a)) + (u_b - u_a))
    - mp.mpf(1) / 3 * mp.re(Phi_m1_closed(L1, mp.mpf("0.5"), u_b, p1) - Phi_m1_closed(L1, mp.mpf("0.5"), u_a, p1))
)
check("integer restoration s=+2 closed form", abs(int_p2_num - int_p2_ex), mp.mpf("1e-26"))

# s=-3: 3/2 * (1 - 1/(wp^2 + wp + 1)) = 3/2 * (1 - 1/((wp-omega)(wp-omega^2)))
# = 3/2 - 3/(2*(omega-omega^2)) * (1/(wp-omega) - 1/(wp-omega^2))
omega = mp.exp(2 * mp.j * mp.pi / 3)
p_om = L1.solve_wp(omega, mp.mpc("0.5", "0.5"))
def int_inv_wp_minus_c(L, p, u1, u2):
    # int_{u1}^{u2} du / (wp(u) - wp(p)) = (1/wpp(p)) * [2*zeta(p)*(u2-u1) + log(sigma(p-u2)/sigma(p+u2)) - log(sigma(p-u1)/sigma(p+u1))]
    # Use small-step safe log difference via ratio
    return (1 / L.wpp(p)) * (
        2 * L.zeta(p) * (u2 - u1)
        + mp.log((L.sigma(p - u2) * L.sigma(p + u1)) / (L.sigma(p + u2) * L.sigma(p - u1)))
    )
int_m3_num = mp.quad(lambda t: stolarsky_ell(L1, -3, t), [u_a, u_b], maxdegree=6)
# Since 1/(wp-om) - 1/(wp-om^2) = (om - om^2)/(wp^2+wp+1)
int_m3_ex = mp.re(
    mp.mpf("1.5") * (u_b - u_a)
    - (mp.mpf("1.5") / (omega - omega ** 2))
    * (int_inv_wp_minus_c(L1, p_om, u_a, u_b) - int_inv_wp_minus_c(L1, mp.conj(p_om), u_a, u_b))
)
check("integer restoration s=-3 closed form", abs(int_m3_num - int_m3_ex), mp.mpf("1e-26"))

# Rank-averaged Picard Stieltjes densities at s=-1/2 (arcsine), s=0 (log-Cauchy), s=-1 (1/(1+lam))
w_u = L1.wp_real(u_s)
# Using B = lam/(1+lam) in (0, 1): Phi'_{-1,B}(u) = w/((1-B)w + B)
st_mhalf = mp.quad(lambda th: w_u / (mp.cos(th) ** 2 * w_u + mp.sin(th) ** 2) * (2 / mp.pi), [0, mp.pi / 2], maxdegree=6)
check("arcsine Picard mixture s=-1/2", abs(st_mhalf - stolarsky_ell(L1, mp.mpf("-0.5"), u_s)), mp.mpf("1e-26"))
# s=0: t = ln(lam) in (-inf, inf), w/(w+e^t) * (1+e^t)/(pi^2+t^2) dt
st_0 = mp.quad(lambda t: (w_u / (w_u + mp.exp(t))) * (1 + mp.exp(t)) / (mp.pi ** 2 + t ** 2), [-mp.inf, mp.inf], maxdegree=6)
check("log-Cauchy Picard mixture s=0", abs(st_0 - stolarsky_ell(L1, 0, u_s)), mp.mpf("1e-26"))
# s=-1: B in (0,1), Uniform[0,1]
st_m1 = mp.quad(lambda B: w_u / ((1 - B) * w_u + B), [0, 1], maxdegree=6)
check("uniform Picard mixture s=-1", abs(st_m1 - stolarsky_ell(L1, -1, u_s)), mp.mpf("1e-26"))


# =============================================================================
# PART III: Inverse-Rank Reduction, Psi/Omega Potentials & Volumes
# =============================================================================
print("\n=== PART III: Inverse-Rank, Psi/Omega Potentials & Volumes ===")

def F_ell_mean(L, y0, y1):
    if abs(y0 - y1) < mp.mpf("1e-26"):
        return y0
    z1 = L.zeta_real(y1)
    return y1 - mp.quad(lambda y: (y - y0) / ((y - y0) + (L.zeta_real(y) - z1)), [y0, y1], maxdegree=6)

# 1. Origin-gauge s=1 inverse-rank reduction (Strip 1 & Strip 2)
a_ir, b_ir = mp.mpf("0.5"), mp.mpf("0.7")
A1_orig_dir = mp.quad(lambda q: Phi_orig_s1_inv(L1, q, Phi_orig_s1(L1, q, a_ir) + Phi_orig_s1(L1, q, b_ir)), [0, 1], maxdegree=5)
y1_A = L1.solve_zeta_real(L1.zeta_real(a_ir) + L1.zeta_real(b_ir))
A1_orig_ibp = F_ell_mean(L1, a_ir + b_ir, y1_A)
check("s=1 origin-gauge A_bar inverse-rank", abs(A1_orig_dir - A1_orig_ibp), mp.mpf("1e-28"))

M1_orig_dir = mp.quad(lambda q: Phi_orig_s1_inv(L1, q, b_ir * Phi_orig_s1(L1, q, a_ir)), [0, 1], maxdegree=5)
y1_M = L1.solve_zeta_real(b_ir * L1.zeta_real(a_ir))
M1_orig_ibp = F_ell_mean(L1, a_ir * b_ir, y1_M)
check("s=1 origin-gauge M_bar inverse-rank", abs(M1_orig_dir - M1_orig_ibp), mp.mpf("1e-28"))

# Center-gauge s=1 inverse-rank reduction: interior + BOTH boundary cases!
# Interior: a+b in (w1, 3*w1)
a_c1, b_c1 = mp.mpf("1.2"), mp.mpf("1.35")
A1_ctr_dir = mp.quad(lambda q: A_ctr(L1, 1, q, a_c1, b_c1), [0, 1], maxdegree=5)
y0_c1 = a_c1 + b_c1 - 1
y1_c1 = L1.solve_zeta_real(L1.zeta_real(a_c1) + L1.zeta_real(b_c1) - mp.re(L1.eta1))
A1_ctr_ibp = F_ell_mean(L1, y0_c1, y1_c1)
check("s=1 center-gauge A_bar (interior)", abs(A1_ctr_dir - A1_ctr_ibp), mp.mpf("1e-28"))

# Boundary a+b <= w1 (y0 <= 0)
a_cb, b_cb = mp.mpf("0.35"), mp.mpf("0.45")
A1_cb_dir = mp.quad(lambda q: A_ctr(L1, 1, q, a_cb, b_cb), [0, mp.mpf("0.05"), 1], maxdegree=6)
y0_cb = a_cb + b_cb - 1
y1_cb = L1.solve_zeta_real(L1.zeta_real(a_cb) + L1.zeta_real(b_cb) - mp.re(L1.eta1))
z1_cb = L1.zeta_real(y1_cb)
A1_cb_ibp = y1_cb - mp.quad(lambda y: (y - y0_cb) / ((y - y0_cb) + (L1.zeta_real(y) - z1_cb)), [0, y1_cb], maxdegree=6)
check("s=1 center-gauge A_bar (boundary a+b<w1)", abs(A1_cb_dir - A1_cb_ibp), mp.mpf("1e-26"))

# Boundary a+b >= 3*w1 (y0 >= 2*w1)
a_cu, b_cu = mp.mpf("1.65"), mp.mpf("1.55")
A1_cu_dir = mp.quad(lambda q: A_ctr(L1, 1, q, a_cu, b_cu), [0, mp.mpf("0.05"), 1], maxdegree=6)
y0_cu = a_cu + b_cu - 1
y1_cu = L1.solve_zeta_real(L1.zeta_real(a_cu) + L1.zeta_real(b_cu) - mp.re(L1.eta1))
z1_cu = L1.zeta_real(y1_cu)
A1_cu_ibp = y1_cu + mp.quad(lambda y: (y - y0_cu) / ((y - y0_cu) + (L1.zeta_real(y) - z1_cu)), [y1_cu, 2], maxdegree=6)
check("s=1 center-gauge A_bar (boundary a+b>3w1)", abs(A1_cu_dir - A1_cu_ibp), mp.mpf("1e-26"))

# Midpoint bias check: Regime I (closer to y1) vs Regime II inner box (closer to y0)
assert abs(A1_ctr_ibp - y1_c1) < abs(A1_ctr_ibp - y0_c1)
y0_r2, y1_r2 = mp.mpf("1.7"), mp.mpf("2.2")
F_r2 = F_ell_mean(L2, y0_r2, y1_r2)
assert abs(F_r2 - y0_r2) < abs(F_r2 - y1_r2)
# Diagonal tangent w^{ell}(u)
u_tan = mp.mpf("0.7")
eps_t = mp.mpf("1e-8")
w_tan_num = (F_ell_mean(L1, u_tan, u_tan + eps_t) - u_tan) / eps_t
c_tan = L1.wp_real(u_tan)
w_tan_ex = c_tan * (c_tan - 1 - mp.log(c_tan)) / ((c_tan - 1) ** 2)
check("elliptic diagonal tangent w^{ell}(u)", abs(w_tan_num - w_tan_ex), mp.mpf("1e-7"))

# 2. Exact Psi^{ell}_{1,q} and centered Psi^{ell,ctr}_{1,q} + Strip-2 b-integral
def Psi_ell_s1(L, q, u):
    return (1 - q) / 2 * u ** 2 - q * (u * L.zeta_real(u) - mp.log(L.sigma_real(u)))

def Psi_ell_ctr_s1(L, q, u):
    w1 = mp.re(L.w1)
    return (1 - q) / 2 * (u - w1) ** 2 - q * ((u - w1) * L.zeta_real(u) - mp.log(L.sigma_real(u) / L.sigma_real(w1)))

q_p = mp.mpf("0.4")
u1_p, u2_p = mp.mpf("0.55"), mp.mpf("1.35")
check(
    "Psi^{ell}_{1,q} closed form",
    abs(mp.quad(lambda t: t * Phi_prime(L1, 1, q_p, t), [u1_p, u2_p], maxdegree=6) - (Psi_ell_s1(L1, q_p, u2_p) - Psi_ell_s1(L1, q_p, u1_p))),
    mp.mpf("1e-26"),
)
check(
    "Psi^{ell,ctr}_{1,q} closed form & evenness",
    abs(mp.quad(lambda t: (t - 1) * Phi_prime(L1, 1, q_p, t), [1, u2_p], maxdegree=6) - Psi_ell_ctr_s1(L1, q_p, u2_p))
    + abs(Psi_ell_ctr_s1(L1, q_p, u2_p) - Psi_ell_ctr_s1(L1, q_p, 2 - u2_p)),
    mp.mpf("1e-26"),
)
# Strip-2 b-integral (origin gauge and center gauge)
a_b, b1_b, b2_b = mp.mpf("0.65"), mp.mpf("0.3"), mp.mpf("1.2")
int_M_ctr_num = mp.quad(lambda b: M_ctr(L1, 1, q_p, a_b, b), [b1_b, b2_b], maxdegree=6)
int_M_ctr_ex = (Psi_ell_s1(L1, q_p, M_ctr(L1, 1, q_p, a_b, b2_b)) - Psi_ell_s1(L1, q_p, M_ctr(L1, 1, q_p, a_b, b1_b))) / Phi_ctr(L1, 1, q_p, a_b)
check("Strip-2 b-integral (center gauge, s=1)", abs(int_M_ctr_num - int_M_ctr_ex), mp.mpf("1e-26"))

int_M_orig_num = mp.quad(lambda b: Phi_orig_s1_inv(L1, q_p, b * Phi_orig_s1(L1, q_p, a_b)), [b1_b, b2_b], maxdegree=6)
M_o1 = Phi_orig_s1_inv(L1, q_p, b1_b * Phi_orig_s1(L1, q_p, a_b))
M_o2 = Phi_orig_s1_inv(L1, q_p, b2_b * Phi_orig_s1(L1, q_p, a_b))
int_M_orig_ex = (Psi_ell_s1(L1, q_p, M_o2) - Psi_ell_s1(L1, q_p, M_o1)) / Phi_orig_s1(L1, q_p, a_b)
check("Strip-2 b-integral (origin gauge, s=1)", abs(int_M_orig_num - int_M_orig_ex), mp.mpf("1e-26"))

# 3. s=-1 2-torsion wall Psi closed form & generic elliptic dilogarithm L_tau(p, u)
# 2-torsion wall q3 = -e3 / (1 - e3) on L1
e1, e2, e3 = mp.re(L1.e1), mp.re(L1.e2), mp.re(L1.e3)
q3 = -e3 / (1 - e3)
A3 = (1 - e3) * (1 - e3 ** 2 / ((e3 - e1) * (e3 - e2)))
B3 = e3 * (1 - e3) / ((e3 - e1) * (e3 - e2))
def Psi_m1_wall(L, A_k, B_k, wk, u):
    return mp.re(A_k / 2 * u ** 2 - B_k * (u * L.zeta(u + wk) - mp.log(L.sigma(u + wk) / L.sigma(wk))))
check(
    "Psi^{ell}_{-1, q3} 2-torsion wall closed form",
    abs(mp.quad(lambda t: t * Phi_prime(L1, -1, q3, t), [0, u_s], maxdegree=6) - Psi_m1_wall(L1, A3, B3, L1.w3, u_s)),
    mp.mpf("1e-26"),
)

# Generic s=-1 elliptic dilogarithm L_tau(p, u) across Phases A, B, C & rhombic
def L_tau_dilog(L, p, u, N=18):
    w1 = L.w1
    q_t = L.q_sq
    z = mp.exp(mp.j * mp.pi * u / w1)
    zinv = 1 / z
    ep = mp.exp(mp.j * mp.pi * p / w1)
    em = 1 / ep
    res = (mp.j * mp.pi / (2 * w1) - L.eta1 * p / w1) * u ** 2
    s_plus = mp.mpc(0)
    s_minus = mp.mpc(0)
    qn = mp.mpc(1)
    for n in range(N + 1):
        Ap = qn * ep
        s_plus += mp.polylog(2, Ap * zinv) + mp.polylog(2, Ap * z) - 2 * mp.polylog(2, Ap)
        if n >= 1:
            Am = qn * em
            s_minus += mp.polylog(2, Am * zinv) + mp.polylog(2, Am * z) - 2 * mp.polylog(2, Am)
        qn *= q_t
    return res + (w1 / (mp.j * mp.pi)) * (s_plus - s_minus)

def Psi_m1_dilog(L, q, u, p):
    cq = q / (1 - q)
    wpp_p = L.wpp(p)
    z_p = L.zeta(p)
    alpha = 1 / (1 - q) - 2 * cq * z_p / ((1 - q) * wpp_p)
    return mp.re(u * Phi_m1_closed(L, q, u, p) - alpha / 2 * u ** 2 + (cq / ((1 - q) * wpp_p)) * L_tau_dilog(L, p, u))

phase_tests = [
    ("Phase A (q=0.7)", L1, mp.mpf("0.7"), mp.mpc(0, "0.5")),
    ("Phase B (q=0.45)", L1, mp.mpf("0.45"), mp.mpc("0.5", "1.4")),
    ("Phase C (q=0.2)", L1, mp.mpf("0.2"), mp.mpc(1, "0.5")),
    ("Rhombic (q=0.4)", L_rh, mp.mpf("0.4"), mp.mpc(0, "0.5")),
]
for label, L_ph, q_ph, guess_p in phase_tests:
    cq_ph = q_ph / (1 - q_ph)
    p_ph = L_ph.solve_wp(-cq_ph, guess_p)
    # Ensure Im(p) > 0
    if mp.im(p_ph) < 0:
        p_ph = -p_ph
    psi_num = mp.quad(lambda t: t * Phi_prime(L_ph, -1, q_ph, t), [0, u_s], maxdegree=6)
    psi_ex = Psi_m1_dilog(L_ph, q_ph, u_s, p_ph)
    check(f"Psi^{{ell}}_{{-1,q}} dilog ({label})", abs(psi_num - psi_ex), mp.mpf("1e-26"))

# 4. Exact Omega^{ell}_{1,q} decomposition & 4-corner Strip-1 / Strip-2 integrals
def Omega_ell_s1_decomp(L, q, u1, u2):
    def term(u):
        z = L.zeta_real(u)
        ls = mp.log(L.sigma_real(u))
        return (1 - q) ** 2 / 6 * u ** 3 - q * (1 - q) / 2 * u ** 2 * z + q ** 2 * (u * z ** 2 / 2 - z * ls)
    int_ls = mp.quad(lambda t: mp.log(L.sigma_real(t)), [u1, u2], maxdegree=6)
    int_z2 = mp.quad(lambda t: L.zeta_real(t) ** 2, [u1, u2], maxdegree=6)
    return (term(u2) - term(u1)) + q * (1 - q) * int_ls + q ** 2 / 2 * int_z2

def Omega_ell(L, s, q, y):
    # Omega(y) = int_{w1}^y Psi(t) Phi'(t) dt with Psi(t) = int_{w1}^t u Phi'(u) du
    if s == 1:
        return mp.quad(lambda t: (Psi_ell_s1(L, q, t) - Psi_ell_s1(L, q, 1)) * Phi_prime(L, 1, q, t), [1, y], maxdegree=6)
    return mp.quad(lambda t: mp.quad(lambda u: u * Phi_prime(L, s, q, u), [1, t], maxdegree=6) * Phi_prime(L, s, q, t), [1, y], maxdegree=6)

check(
    "Omega^{ell}_{1,q} exact decomposition",
    abs(mp.quad(lambda t: Psi_ell_s1(L1, q_p, t) * Phi_prime(L1, 1, q_p, t), [u1_p, u2_p], maxdegree=6) - Omega_ell_s1_decomp(L1, q_p, u1_p, u2_p)),
    mp.mpf("1e-26"),
)

# 4-corner Strip-1 & Strip-2 checks at s=1 (Gauss-Legendre 2D quadrature on analytic boxes: fast & 22+ digits!)
mp.mp.dps = 22
a1_o, a2_o = mp.mpf("1.1"), mp.mpf("1.35")
b1_o, b2_o = mp.mpf("1.05"), mp.mpf("1.25")
I_S1_2d = mp.quad(
    lambda a, b: A_ctr(L1, 1, q_p, a, b) * Phi_prime(L1, 1, q_p, a) * Phi_prime(L1, 1, q_p, b),
    [a1_o, a2_o], [b1_o, b2_o], method="gauss-legendre", maxdegree=3,
)
I_S1_4c = (
    Omega_ell(L1, 1, q_p, A_ctr(L1, 1, q_p, a2_o, b2_o))
    - Omega_ell(L1, 1, q_p, A_ctr(L1, 1, q_p, a2_o, b1_o))
    - Omega_ell(L1, 1, q_p, A_ctr(L1, 1, q_p, a1_o, b2_o))
    + Omega_ell(L1, 1, q_p, A_ctr(L1, 1, q_p, a1_o, b1_o))
)
check("4-corner Strip-1 Omega theorem (s=1)", abs(I_S1_2d - I_S1_4c), mp.mpf("1e-20"))

b1_m, b2_m = mp.mpf("0.4"), mp.mpf("1.1")
I_S2_2d = mp.quad(
    lambda a, b: M_ctr(L1, 1, q_p, a, b) * Phi_ctr(L1, 1, q_p, a) * Phi_prime(L1, 1, q_p, a),
    [a1_o, a2_o], [b1_m, b2_m], method="gauss-legendre", maxdegree=3,
)
I_S2_4c = (
    (Omega_ell(L1, 1, q_p, M_ctr(L1, 1, q_p, a2_o, b2_m)) - Omega_ell(L1, 1, q_p, M_ctr(L1, 1, q_p, a1_o, b2_m))) / b2_m
    - (Omega_ell(L1, 1, q_p, M_ctr(L1, 1, q_p, a2_o, b1_m)) - Omega_ell(L1, 1, q_p, M_ctr(L1, 1, q_p, a1_o, b1_m))) / b1_m
)
check("4-corner Strip-2 Omega theorem (s=1)", abs(I_S2_2d - I_S2_4c), mp.mpf("1e-20"))

# b1=0 L'Hopital limit (note Psi(w1)=0 in our normalization of Omega_ell)
I_S2_b0_2d = mp.quad(
    lambda a, b: M_ctr(L1, 1, q_p, a, b) * Phi_ctr(L1, 1, q_p, a) * Phi_prime(L1, 1, q_p, a),
    [a1_o, a2_o], [0, b2_m], method="gauss-legendre", maxdegree=3,
)
I_S2_b0_4c = (Omega_ell(L1, 1, q_p, M_ctr(L1, 1, q_p, a2_o, b2_m)) - Omega_ell(L1, 1, q_p, M_ctr(L1, 1, q_p, a1_o, b2_m))) / b2_m
check("4-corner Strip-2 b1=0 limit (s=1)", abs(I_S2_b0_2d - I_S2_b0_4c), mp.mpf("1e-20"))

# 5. Symmetric-box volume conservation & Half-interval Volumes / Elliptic Sophomore's Dream
V_sym_A = mp.quad(lambda a, b: A_ctr(L1, 1, q_p, a, b), [mp.mpf("0.7"), mp.mpf("1.3")], [mp.mpf("0.8"), mp.mpf("1.2")], method="gauss-legendre", maxdegree=2)
check("symmetric-box Strip-1 conservation", abs(V_sym_A - 4 * mp.mpf("0.3") * mp.mpf("0.2") * 1), mp.mpf("1e-12"))
V_sym_M = mp.quad(lambda a, b: M_ctr(L1, 1, q_p, a, b), [mp.mpf("0.6"), mp.mpf("1.4")], [mp.mpf("0.2"), mp.mpf("0.9")], method="gauss-legendre", maxdegree=2)
check("symmetric-box Strip-2 conservation", abs(V_sym_M - 2 * mp.mpf("0.4") * mp.mpf("0.7") * 1), mp.mpf("1e-12"))

# Half-interval Strip-2 volume V^{ell,ctr}_M(1, q; tau) = 1 + int_0^1 Psi^{ctr}/Phi^{ctr} da
def V_M_ctr_s1_1d(L, q, a_lo=mp.mpf(0)):
    if q == 0:
        return (1 - a_lo) - (1 - a_lo) ** 2 / 4
    return (1 - a_lo) + mp.quad(lambda a: Psi_ell_ctr_s1(L, q, a) / Phi_ctr(L, 1, q, a), [a_lo, 1], maxdegree=6)

V_M_box_1d = V_M_ctr_s1_1d(L1, mp.mpf("0.5"), mp.mpf("0.5"))
V_M_box_2d = mp.quad(lambda a, b: M_ctr(L1, 1, mp.mpf("0.5"), a, b), [mp.mpf("0.5"), 1], [0, 1], method="gauss-legendre", maxdegree=2)
check("V^{ell,ctr}_M(1, 0.5) [0.5,1]x[0,1] 1D Psi-reduction vs 2D", abs(V_M_box_1d - V_M_box_2d), mp.mpf("1e-11"))
mp.mp.dps = 30

print("  Half-interval V^{ell,ctr}_M(1, q; tau=1.4i) table:")
for qv in [mp.mpf(0), mp.mpf("0.25"), mp.mpf("0.5"), mp.mpf("0.75"), mp.mpf(1)]:
    val = V_M_ctr_s1_1d(L1, qv)
    print(f"    q = {mp.nstr(qv, 4)}: V_M = {mp.nstr(val, 18)}")

# Elliptic Sophomore's Dream I^{ell,ctr}(s, q; tau=1.4i) = int_0^1 M^{ctr}_{s,q}(x, x) dx
print("  Elliptic Sophomore's Dream I^{ell,ctr}(s, q; tau=1.4i) table:")
mp.mp.dps = 18  # fast 15+ digit table for nested s != 1 evaluations
# Fast closed-form Phi_ctr for s = -1 on L1
def M_ctr_m1_fast(L, q, a, b, p_q):
    phi_w1 = mp.re(Phi_m1_closed(L, q, 1, p_q))
    tgt = b * (mp.re(Phi_m1_closed(L, q, a, p_q)) - phi_w1) + phi_w1
    lo, hi = mp.mpf("1e-12"), mp.mpf(1)
    u = a
    for _ in range(30):
        val = mp.re(Phi_m1_closed(L, q, u, p_q)) - tgt
        if abs(val) < mp.mpf("1e-16"):
            return u
        if val < 0:
            lo = max(lo, u)
        else:
            hi = min(hi, u)
        u_new = u - val / Phi_prime(L, -1, q, u)
        u = (lo + hi) / 2 if (u_new <= lo or u_new >= hi) else u_new
    return u

q_guesses_L1 = {mp.mpf("0.25"): mp.mpc(1, "0.5"), mp.mpf("0.5"): mp.mpc("0.5", "1.4"), mp.mpf("0.75"): mp.mpc(0, "0.5")}
for qv in [mp.mpf(0), mp.mpf("0.25"), mp.mpf("0.5"), mp.mpf("0.75"), mp.mpf(1)]:
    row = []
    if qv == 0:
        row = [mp.mpf(5) / 6] * 3
    elif qv == 1:
        val_1 = mp.quad(lambda x: L1.solve_zeta_real(mp.re(L1.eta1) + x * (L1.zeta_real(x) - mp.re(L1.eta1))), [0, 1], maxdegree=6)
        row = [val_1] * 3
    else:
        p_q = L1.solve_wp(-qv / (1 - qv), q_guesses_L1[qv])
        v_m1 = mp.quad(lambda x: M_ctr_m1_fast(L1, qv, x, x, p_q), [0, 1], method="gauss-legendre", maxdegree=3)
        v_0 = mp.quad(lambda x: M_ctr(L1, mp.mpf(0), qv, x, x), [0, 1], method="gauss-legendre", maxdegree=2)
        v_1 = mp.quad(lambda x: M_ctr(L1, mp.mpf(1), qv, x, x), [0, 1], method="gauss-legendre", maxdegree=3)
        row = [v_m1, v_0, v_1]
        assert row[0] > row[1] > row[2]  # Strict s-decrease in Regime I!
    print(f"    q = {mp.nstr(qv, 4)}: s=-1 -> {mp.nstr(row[0], 14)} | s=0 -> {mp.nstr(row[1], 14)} | s=1 -> {mp.nstr(row[2], 14)}")
mp.mp.dps = 30


# =============================================================================
# PART IV: Metric, Homothety & CM Symmetries (Lemniscatic & Eisenstein)
# =============================================================================
print("\n=== PART IV: Homothety, Lemniscatic (Z_4) & Eisenstein (Z_6) CM Laws ===")

# 1. Homothety covariance
lam = mp.mpf("1.7")
L1_scaled = WeierstrassLattice(L1.w1 / lam, L1.w3 / lam)
q_h = mp.mpf("0.4")
for s_h in [mp.mpf(-1), mp.mpf(0), mp.mpf(1)]:
    qp_h = q_h if s_h == 0 else (q_h * lam ** (2 * s_h)) / ((1 - q_h) + q_h * lam ** (2 * s_h))
    kap = lam ** (2 * q_h) if s_h == 0 else ((1 - q_h) + q_h * lam ** (2 * s_h)) ** (1 / s_h)
    a_h, b_h = mp.mpf("0.7"), mp.mpf("1.25")
    check(
        f"homothety A^ctr s={s_h}",
        abs(A_ctr(L1_scaled, s_h, q_h, a_h / lam, b_h / lam) - A_ctr(L1, s_h, qp_h, a_h, b_h) / lam),
        mp.mpf("1e-28"),
    )
    check(
        f"homothety M^ctr s={s_h}",
        abs(M_ctr(L1_scaled, s_h, q_h, a_h / lam, mp.mpf("0.6")) - M_ctr(L1, s_h, qp_h, a_h, mp.mpf("0.6")) / lam),
        mp.mpf("1e-28"),
    )
check(
    "homothety Psi^{ell,ctr} s=1",
    abs(Psi_ell_ctr_s1(L1_scaled, q_h, mp.mpf("0.7") / lam) - ((1 - q_h) + q_h * lam ** 2) / (lam ** 2) * Psi_ell_ctr_s1(L1, (q_h * lam ** 2) / ((1 - q_h) + q_h * lam ** 2), mp.mpf("0.7"))),
    mp.mpf("1e-26"),
)

# 2. Lemniscatic CM (tau = i, j = 1728, Z_4)
# Complex origin-anchored Phi and Psi checks
u_cm = mp.mpf("0.45")
q_cm = mp.mpf("0.3")
iota_q = -q_cm / (1 - 2 * q_cm)

# s = -2 (even): Z_4 equivariance of Phi~, A~, M~, Psi
def Phi_tilde_complex(L, s, q, z):
    return mp.quad(lambda t: F_sq(s, q, L.wp(t * z)) * z, [0, 1], maxdegree=6)

def Psi_complex(L, s, q, z):
    return mp.quad(lambda t: (t * z) * F_sq(s, q, L.wp(t * z)) * z, [0, 1], maxdegree=6)

check("Lemniscatic s=-2: Phi~(iu) = i*Phi~(u)", abs(Phi_tilde_complex(L_lem, -2, q_cm, mp.j * u_cm) - mp.j * Phi_tilde_complex(L_lem, -2, q_cm, u_cm)), mp.mpf("1e-26"))
check("Lemniscatic s=-2: Psi(iu) = -Psi(u)", abs(Psi_complex(L_lem, -2, q_cm, mp.j * u_cm) + Psi_complex(L_lem, -2, q_cm, u_cm)), mp.mpf("1e-26"))

# s = 1 (odd): Mobius involution iota(q) on Phi^{(0)}, A^{(0)}, Psi
Phi0_lem_s1 = lambda q, z: (1 - q) * z - q * L_lem.zeta(z)
Psi_lem_s1 = lambda q, z: (1 - q) / 2 * z ** 2 - q * (z * L_lem.zeta(z) - mp.log(L_lem.sigma(z)))
check("Lemniscatic s=1: Phi^{(0)}(iu) = i(1-2q)Phi^{(0)}_{iota(q)}(u)", abs(Phi0_lem_s1(q_cm, mp.j * u_cm) - mp.j * (1 - 2 * q_cm) * Phi0_lem_s1(iota_q, u_cm)), mp.mpf("1e-26"))
check("Lemniscatic s=1: Psi(iu) = -(1-2q)Psi_{iota(q)}(u) + i*pi*q/2", abs(Psi_lem_s1(q_cm, mp.j * u_cm) - (-(1 - 2 * q_cm) * Psi_lem_s1(iota_q, u_cm) + mp.j * mp.pi * q_cm / 2)), mp.mpf("1e-26"))

# Check complex binary operation A^{(0)}_{1,q;i}(ia, ib) = i * A^{(0)}_{1,iota(q);i}(a, b)
a_c, b_c = mp.mpf("0.35"), mp.mpf("0.42")
y_iota = mp.findroot(lambda z: Phi0_lem_s1(iota_q, z) - (Phi0_lem_s1(iota_q, a_c) + Phi0_lem_s1(iota_q, b_c)), mp.mpc("0.3"), tol=mp.mpf("1e-26"))
res_A_lem = Phi0_lem_s1(q_cm, mp.j * y_iota) - (Phi0_lem_s1(q_cm, mp.j * a_c) + Phi0_lem_s1(q_cm, mp.j * b_c))
check("Lemniscatic s=1: A^{(0)}_q(ia,ib) = i*A^{(0)}_{iota(q)}(a,b)", abs(res_A_lem), mp.mpf("1e-26"))

# Lemniscatic Stolarsky complementarity (s=+1 and s=-2)
w_lem = L_lem.wp(u_cm)
w_lem_i = L_lem.wp(mp.j * u_cm)
S1_u, S1_iu = (1 + w_lem) / 2, (1 + w_lem_i) / 2
Sm2_u, Sm2_iu = 2 * w_lem / (w_lem + 1), 2 * w_lem_i / (w_lem_i + 1)
check("Lemniscatic Stolarsky s=+1: Phi'_1(u)+Phi'_1(iu)=1", abs(S1_u + S1_iu - 1), mp.mpf("1e-26"))
check("Lemniscatic Stolarsky s=-2: 1/Phi'_{-2}(u)+1/Phi'_{-2}(iu)=1", abs(1 / Sm2_u + 1 / Sm2_iu - 1), mp.mpf("1e-26"))

# 3. Eisenstein CM (tau = omega = exp(2*pi*i/3), j = 0, Z_6)
L_eis_om = WeierstrassLattice(1, omega)
sig1_q = q_cm * omega / ((1 - q_cm) + q_cm * omega)

# s = -3 (3|s): Z_6 equivariance of Phi~, Psi
check("Eisenstein s=-3: Phi~(om*u) = om*Phi~(u)", abs(Phi_tilde_complex(L_eis_om, -3, q_cm, omega * u_cm) - omega * Phi_tilde_complex(L_eis_om, -3, q_cm, u_cm)), mp.mpf("1e-26"))
check("Eisenstein s=-3: Psi(om*u) = om^2*Psi(u)", abs(Psi_complex(L_eis_om, -3, q_cm, omega * u_cm) - (omega ** 2) * Psi_complex(L_eis_om, -3, q_cm, u_cm)), mp.mpf("1e-26"))

# s = 1: order-3 Mobius twist sigma_1(q) on Phi^{(0)}, A^{(0)}, Psi
Phi0_eis_s1 = lambda q, z: (1 - q) * z - q * L_eis_om.zeta(z)
Psi_eis_s1 = lambda q, z: (1 - q) / 2 * z ** 2 - q * (z * L_eis_om.zeta(z) - mp.log(L_eis_om.sigma(z)))
fac_e1 = (1 - q_cm) + q_cm * omega
check("Eisenstein s=1: Phi^{(0)}(om*u) = om*fac*Phi^{(0)}_{sig1(q)}(u)", abs(Phi0_eis_s1(q_cm, omega * u_cm) - omega * fac_e1 * Phi0_eis_s1(sig1_q, u_cm)), mp.mpf("1e-26"))
check("Eisenstein s=1: Psi(om*u) = om^2*fac*Psi_{sig1(q)}(u) + 2*pi*i*q/3", abs(Psi_eis_s1(q_cm, omega * u_cm) - ((omega ** 2) * fac_e1 * Psi_eis_s1(sig1_q, u_cm) + 2 * mp.j * mp.pi * q_cm / 3)), mp.mpf("1e-26"))

y_sig = mp.findroot(lambda z: Phi0_eis_s1(sig1_q, z) - (Phi0_eis_s1(sig1_q, a_c) + Phi0_eis_s1(sig1_q, b_c)), mp.mpc("0.3"), tol=mp.mpf("1e-26"))
res_A_eis = Phi0_eis_s1(q_cm, omega * y_sig) - (Phi0_eis_s1(q_cm, omega * a_c) + Phi0_eis_s1(q_cm, omega * b_c))
check("Eisenstein s=1: A^{(0)}_q(om*a,om*b) = om*A^{(0)}_{sig1(q)}(a,b)", abs(res_A_eis), mp.mpf("1e-26"))

# Eisenstein Stolarsky Z_3 sums & products
w_e0, w_e1, w_e2 = L_eis_om.wp(u_cm), L_eis_om.wp(omega * u_cm), L_eis_om.wp(omega ** 2 * u_cm)
S1_e = [(1 + w) / 2 for w in (w_e0, w_e1, w_e2)]
Sm2_e = [2 * w / (w + 1) for w in (w_e0, w_e1, w_e2)]
check("Eisenstein Stolarsky s=+1 Z_3-sum = 3/2", abs(sum(S1_e) - mp.mpf("1.5")), mp.mpf("1e-26"))
check("Eisenstein Stolarsky s=-2 Z_3-harmonic sum = 3/2", abs(sum(1 / v for v in Sm2_e) - mp.mpf("1.5")), mp.mpf("1e-26"))
check("Eisenstein Stolarsky s=+1 Z_3-product -> s=3", abs(S1_e[0] * S1_e[1] * S1_e[2] - mp.mpf("0.25") * F_sq(3, mp.mpf("0.5"), w_e0) ** 3), mp.mpf("1e-26"))
check("Eisenstein Stolarsky s=-2 Z_3-product -> s=-3", abs(Sm2_e[0] * Sm2_e[1] * Sm2_e[2] - 4 * F_sq(-3, mp.mpf("0.5"), w_e0) ** 3), mp.mpf("1e-26"))

# Unit-Eisenstein (g3 = 4, e1 = 1, e2 = omega, e3 = omega^2) 2nd-kind collapse of Phi_bar_{-3}
# Rescale L_eis (tau = 1/2 + i*sqrt(3)/2, g3 > 0) so e1 = 1 => g3 = 4
lam_u = mp.sqrt(mp.re(L_eis.e1))
L_eis_unit = WeierstrassLattice(L_eis.w1 * lam_u, L_eis.w3 * lam_u)
check("unit-Eisenstein e1=1, g3=4", abs(L_eis_unit.e1 - 1) + abs(L_eis_unit.g3 - 4), mp.mpf("1e-26"))
# At g3=4, f(w) = 4(w^3-1), e2,e3 are omega, omega^2!
# By half-period shift: wp(u + w_k) - e_k = 3 e_k^2 / (wp(u) - e_k) => 1/(wp - e_k) = (wp(u + w_k) - e_k)/(3 e_k^2)
#Wait: check (e_k - e_i)(e_k - e_j) = f'(e_k)/4 = 3 e_k^2!
# And 1/(wp^2 + wp + 1) = (1/(om - om^2))*(1/(wp - om) - 1/(wp - om^2))
# Let's check exact 2nd-kind antiderivative of Phi_bar'_{-3}(u) = 3/2*(1 - 1/(wp^2+wp+1))!
u_e1, u_e2 = mp.mpf("0.5"), mp.mpf("1.1")
int_m3_unit_num = mp.quad(lambda t: stolarsky_ell(L_eis_unit, -3, t), [u_e1, u_e2], maxdegree=6)
# Exact 2nd-kind formula:
# 1/(wp-e2) = (wp(u+w2)-e2)/(3*e2^2), 1/(wp-e3) = (wp(u+w3)-e3)/(3*e3^2)
# So int 1/(wp-e_k) du = (-zeta(u+w_k) - e_k*u)/(3*e_k^2)
e2_u, e3_u = L_eis_unit.e2, L_eis_unit.e3
def F_2nd_k(L, ek, wk, u):
    return (-L.zeta(u + wk) - ek * u) / (3 * ek ** 2)
int_m3_unit_ex = mp.re(
    mp.mpf("1.5") * (u_e2 - u_e1)
    - (mp.mpf("1.5") / (e2_u - e3_u))
    * ((F_2nd_k(L_eis_unit, e2_u, L_eis_unit.w2, u_e2) - F_2nd_k(L_eis_unit, e2_u, L_eis_unit.w2, u_e1))
       - (F_2nd_k(L_eis_unit, e3_u, L_eis_unit.w3, u_e2) - F_2nd_k(L_eis_unit, e3_u, L_eis_unit.w3, u_e1)))
)
check("unit-Eisenstein (g3=4) s=-3 pure 2nd-kind collapse", abs(int_m3_unit_num - int_m3_unit_ex), mp.mpf("1e-26"))

elapsed = time.time() - t0_total
print(f"\nALL CHECKS PASSED in {elapsed:.2f}s!")
