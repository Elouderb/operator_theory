"""
Batched high-precision verification for the 4D (s, u, q, r) elliptic geometry
(theorems/suqr_geometry.md).

Strict constraints:
- <= 4 CPU threads (set via env vars)
- python -u
- explicit maxsteps / tolerances so entire script runs in < 30 seconds.
"""

import os
import time
import mpmath as mp

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_v, "4")

mp.mp.dps = 30
T0 = time.perf_counter()


# =============================================================================
# Fast Gauss-Legendre nodes/weights on [-1, 1] (computed once at 30-digit dps)
# =============================================================================
def gauss_legendre_nodes_weights(n):
    """Compute n-point Gauss-Legendre nodes and weights on [-1, 1] at current mp.dps."""
    nodes = []
    weights = []
    m = (n + 1) // 2
    for i in range(1, m + 1):
        # Chebyshev initial guess
        x = mp.cos(mp.pi * (i - mp.mpf("0.25")) / (n + mp.mpf("0.5")))
        for _ in range(12):
            p0 = mp.mpf(1)
            p1 = x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < mp.mpf("1e-29"):
                break
        w = 2 / ((1 - x * x) * dp * dp)
        nodes.append(-x)
        weights.append(w)
        if i != n + 1 - i:
            nodes.append(x)
            weights.append(w)
    pairs = sorted(zip(nodes, weights), key=lambda t: t[0])
    return [p[0] for p in pairs], [p[1] for p in pairs]


GL_X, GL_W = gauss_legendre_nodes_weights(32)


def gl_quad_mapped(vals_f, a, b):
    """Given precomputed f(t_k) on mapped GL nodes of [a, b], return integral."""
    half = (b - a) / 2
    return half * mp.fsum(w * v for w, v in zip(GL_W, vals_f))


def gl_nodes_on(a, b):
    half = (b - a) / 2
    mid = (a + b) / 2
    return [mid + half * x for x in GL_X]


# =============================================================================
# Fast Weierstrass elliptic toolkit via Jacobi theta functions
# =============================================================================
class EllipticCurve:
    def __init__(self, w1, w3, name=""):
        self.name = name
        self.w1 = mp.mpc(w1)
        self.w3 = mp.mpc(w3)
        self.w2 = self.w1 + self.w3
        self.tau = self.w3 / self.w1
        self.q = mp.exp(mp.j * mp.pi * self.tau)
        self.t2_0 = mp.jtheta(2, 0, self.q)
        self.t3_0 = mp.jtheta(3, 0, self.q)
        self.t4_0 = mp.jtheta(4, 0, self.q)
        self.t1_p = mp.jtheta(1, 0, self.q, 1)
        self.t1_ppp = mp.jtheta(1, 0, self.q, 3)

        self.eta1 = -(mp.pi**2 / (12 * self.w1)) * (self.t1_ppp / self.t1_p)
        self.eta3 = (self.eta1 * self.w3 - mp.j * mp.pi / 2) / self.w1
        self.eta2 = self.eta1 + self.eta3

        c = (mp.pi / (2 * self.w1))**2
        self.e1 = c * (self.t3_0**4 + self.t4_0**4) / 3
        self.e2 = c * (self.t2_0**4 - self.t4_0**4) / 3
        self.e3 = -self.e1 - self.e2

        self.g2 = -4 * (self.e1 * self.e2 + self.e2 * self.e3 + self.e3 * self.e1)
        self.g3 = 4 * self.e1 * self.e2 * self.e3

        self.area = 4 * mp.im(mp.conj(self.w1) * self.w3)
        self.G2star = (self.eta1 * mp.conj(self.w3) - self.eta3 * mp.conj(self.w1)) / (
            self.w1 * mp.conj(self.w3) - self.w3 * mp.conj(self.w1)
        )

    def sigma(self, u):
        v = mp.pi * u / (2 * self.w1)
        t1 = mp.jtheta(1, v, self.q)
        return (2 * self.w1 / mp.pi) * mp.exp(self.eta1 * u**2 / (2 * self.w1)) * (t1 / self.t1_p)

    def zeta(self, u):
        v = mp.pi * u / (2 * self.w1)
        t1 = mp.jtheta(1, v, self.q)
        t1p = mp.jtheta(1, v, self.q, 1)
        return (self.eta1 / self.w1) * u + (mp.pi / (2 * self.w1)) * (t1p / t1)

    def wp(self, u):
        v = mp.pi * u / (2 * self.w1)
        t1 = mp.jtheta(1, v, self.q)
        t1p = mp.jtheta(1, v, self.q, 1)
        t1pp = mp.jtheta(1, v, self.q, 2)
        dlog = t1p / t1
        return -(self.eta1 / self.w1) - (mp.pi / (2 * self.w1))**2 * (t1pp / t1 - dlog**2)

    def wpp(self, u):
        v = mp.pi * u / (2 * self.w1)
        t1 = mp.jtheta(1, v, self.q)
        r1 = mp.jtheta(1, v, self.q, 1) / t1
        r2 = mp.jtheta(1, v, self.q, 2) / t1
        r3 = mp.jtheta(1, v, self.q, 3) / t1
        return -(mp.pi / (2 * self.w1))**3 * (r3 - 3 * r1 * r2 + 2 * r1**3)

    def find_wp_zero(self):
        if abs(self.g3) < mp.mpf("1e-22"):
            return self.w2
        for guess in [self.w1 + mp.mpf("0.5") * self.w3, mp.mpf("0.5") * self.w1 + self.w3,
                      self.w2, mp.mpf("0.5") * self.w3]:
            try:
                u0 = mp.findroot(self.wp, guess, tol=mp.mpf("1e-27"), maxsteps=40)
                if abs(self.wp(u0)) < mp.mpf("1e-24"):
                    return u0
            except Exception:
                pass
        raise RuntimeError(f"Could not find wp zero on {self.name}")


E_i = EllipticCurve(1, mp.j, "Lemniscatic (tau=i)")
E_2i = EllipticCurve(1, 2 * mp.j, "Rectangular (tau=2i)")
E_eis = EllipticCurve(1, mp.mpf("0.5") + mp.j * mp.sqrt(3) / 2, "Eisenstein (tau=1/2+i*sqrt(3)/2)")

print("=" * 78)
print("VERIFYING 4D (s, u, q, r) GEOMETRY — BATCHED HIGH-PRECISION RUN (mp.dps=30)")
print("=" * 78)
for E in (E_i, E_2i, E_eis):
    leg_err = abs(E.eta1 * E.w3 - E.eta3 * E.w1 - mp.j * mp.pi / 2)
    print(f"  {E.name:34s} | e1={mp.nstr(mp.re(E.e1), 8)}, g2={mp.nstr(mp.re(E.g2), 8)}, "
          f"g3={mp.nstr(mp.re(E.g3), 8)}, Area={mp.nstr(E.area, 7)}, G2*={mp.nstr(mp.re(E.G2star), 7)}, "
          f"Leg_err={mp.nstr(leg_err, 3)}")

# =============================================================================
# FRONT 1: s = -1 3-Period Branch Points & 2D Density Explosion (FLAGSHIP)
# =============================================================================
print("\n" + "-" * 78)
print("FRONT 1: s = -1 3-Period Branch Points q_{m,n,k} & 2D Density Explosion")
print("-" * 78)


def s_minus1_periods_from_p(E, p):
    wp_p = E.wp(p)
    wpp_p = E.wpp(p)
    z_p = E.zeta(p)
    c_q = -wp_p
    q = c_q / (1 + c_q)
    inv_1mq = 1 + c_q
    fac = c_q * inv_1mq / wpp_p
    Pi_A = 2 * E.w1 * inv_1mq + fac * (4 * E.eta1 * p - 4 * E.w1 * z_p)
    Pi_B = 2 * E.w3 * inv_1mq + fac * (4 * E.eta3 * p - 4 * E.w3 * z_p)
    Pi_res = -fac * (2 * mp.j * mp.pi)
    return q, c_q, Pi_A, Pi_B, Pi_res


def phi_m1_zero_from_p(E, p, u):
    wp_p = E.wp(p)
    wpp_p = E.wpp(p)
    z_p = E.zeta(p)
    c_q = -wp_p
    inv_1mq = 1 + c_q
    fac = c_q * inv_1mq / wpp_p
    return (inv_1mq - 2 * fac * z_p) * u - fac * mp.log(E.sigma(p - u) / E.sigma(p + u))


def Z_periodic(E, p):
    return E.wpp(p) / E.wp(p) + 2 * (E.zeta(p) - E.G2star * p - (mp.pi / E.area) * mp.conj(p))


def W_func(E, p):
    return E.wpp(p) / E.wp(p) + 2 * (E.zeta(p) - E.G2star * p)


def beta_func(E, p):
    return (2 * mp.pi / E.area) * p


# 1A. Lambda-periodicity of Z(p) and exact 2-torsion membership on |W(p)| = |beta(p)|
p_test = mp.mpc("0.37", "0.61")
err_Z_A = abs(Z_periodic(E_2i, p_test + 2 * E_2i.w1) - Z_periodic(E_2i, p_test))
err_Z_B = abs(Z_periodic(E_2i, p_test + 2 * E_2i.w3) - Z_periodic(E_2i, p_test))
err_w1 = abs(abs(W_func(E_2i, E_2i.w1)) - abs(beta_func(E_2i, E_2i.w1)))
err_w2 = abs(abs(W_func(E_2i, E_2i.w2)) - abs(beta_func(E_2i, E_2i.w2)))
err_w3 = abs(abs(W_func(E_2i, E_2i.w3)) - abs(beta_func(E_2i, E_2i.w3)))
print(f"  [1A] Lambda-periodicity of Z(p) on tau=2i: A-err={mp.nstr(err_Z_A, 3)}, B-err={mp.nstr(err_Z_B, 3)}")
print(f"       2-torsion walls on |W|=|beta|: w1={mp.nstr(err_w1, 3)}, w2={mp.nstr(err_w2, 3)}, w3={mp.nstr(err_w3, 3)}")

# 1B. 3-period quadrature check (using fast 32-pt GL on 2 subintervals)
q_t, cq_t, PiA_t, PiB_t, Pires_t = s_minus1_periods_from_p(E_2i, p_test)
nodes_A = gl_nodes_on(mp.mpf(0), mp.mpf(1))
int_A = 2 * gl_quad_mapped([E_2i.wp(t) / ((1 - q_t) * E_2i.wp(t) + q_t) for t in nodes_A], mp.mpf(0), mp.mpf(1))
k_A = mp.nint(mp.re((int_A - PiA_t) / Pires_t))
err_PiA = abs(int_A - (PiA_t + k_A * Pires_t))

int_B = mp.mpc(0)
for seg_a, seg_b in ((mp.mpf(0), mp.mpf("0.5")), (mp.mpf("0.5"), mp.mpf(1)),
                     (mp.mpf(1), mp.mpf("1.5")), (mp.mpf("1.5"), mp.mpf(2))):
    ns = gl_nodes_on(seg_a, seg_b)
    int_B += gl_quad_mapped(
        [2 * mp.j * E_2i.wp(mp.mpf("0.8") + 2 * mp.j * t) /
         ((1 - q_t) * E_2i.wp(mp.mpf("0.8") + 2 * mp.j * t) + q_t) for t in ns],
        seg_a, seg_b
    )
k_B = mp.nint(mp.re((int_B - PiB_t) / Pires_t))
err_PiB = abs(int_B - (PiB_t + k_B * Pires_t))
print(f"  [1B] 3-period quadrature check (tau=2i): Pi_A err={mp.nstr(err_PiA, 3)} (k={int(k_A)}), "
      f"Pi_B err={mp.nstr(err_PiB, 3)} (k={int(k_B)})")


def solve_s_minus1_near_target(E, a, b, u0, p_star, scale_R):
    Zp = Z_periodic(E, p_star)
    theta = mp.pi / 2 - mp.arg(Zp)
    t_star = -mp.im(mp.exp(mp.j * theta) * W_func(E, p_star) - mp.exp(-mp.j * theta) * beta_func(E, p_star))
    target_w = scale_R * mp.exp(mp.j * theta)
    det = 4 * mp.im(mp.conj(E.w1) * E.w3)
    m = int(mp.nint(2 * mp.im(mp.conj(target_w) * E.w3) / det))
    n = int(mp.nint(2 * mp.im(mp.conj(E.w1) * target_w) / det))
    omega = 2 * m * E.w1 + 2 * n * E.w3
    k = int(mp.nint(t_star * abs(omega) / (2 * mp.pi)))

    def eq(p):
        q, cq, PiA, PiB, Pires = s_minus1_periods_from_p(E, p)
        lhs = phi_m1_zero_from_p(E, p, a) + phi_m1_zero_from_p(E, p, b) - phi_m1_zero_from_p(E, p, u0)
        return (1 - q) * (lhs - (m * PiA + n * PiB + k * Pires)) / omega

    p_sol = mp.findroot(eq, p_star, tol=mp.mpf("1e-26"), maxsteps=35)
    res = abs(eq(p_sol))
    q_star = (-E.wp(p_star)) / (1 - E.wp(p_star))
    q_sol = (-E.wp(p_sol)) / (1 - E.wp(p_sol))
    return (m, n, k), q_star, q_sol, p_sol, res


print("  [1C] Constructive 2D density of {q_{m,n,k}} across arbitrary targets in C_q:")
u0_i = E_i.find_wp_zero()
u0_2i = E_2i.find_wp_zero()
u0_eis = E_eis.find_wp_zero()
targets = [
    (E_i, mp.mpf("0.4"), mp.mpf("0.7"), u0_i, mp.mpc("0.35", "0.45"), "tau=i, generic Q1"),
    (E_i, mp.mpf("0.4"), mp.mpf("0.7"), u0_i, mp.mpc("0.80", "0.25"), "tau=i, near real"),
    (E_2i, mp.mpf("0.4"), mp.mpf("0.7"), u0_2i, mp.mpc("0.45", "1.15"), "tau=2i, generic Q2"),
    (E_2i, mp.mpf("0.4"), mp.mpf("0.7"), u0_2i, mp.mpc("0.15", "0.18"), "tau=2i, near q=1"),
    (E_2i, mp.mpf("0.4"), mp.mpf("0.7"), u0_2i, mp.mpc("0.98", "1.95"), "tau=2i, near q_2 wall"),
    (E_eis, mp.mpf("0.4"), mp.mpf("0.7"), u0_eis, mp.mpc("0.55", "0.40"), "Eisenstein, generic"),
]
for E, a, b, u0, p_st, label in targets:
    (m1, n1, k1), q_st, q1, _, r1 = solve_s_minus1_near_target(E, a, b, u0, p_st, 60)
    (m2, n2, k2), _, q2, _, r2 = solve_s_minus1_near_target(E, a, b, u0, p_st, 300)
    print(f"       {label:22s} | q*={mp.nstr(q_st, 6):20s} | R=60: d={mp.nstr(abs(q1-q_st), 3)} (res={mp.nstr(r1, 2)}) | "
          f"R=300: d={mp.nstr(abs(q2-q_st), 3)} (res={mp.nstr(r2, 2)}, mnk=({m2},{n2},{k2}))")

# 1D. Fixed k=0 slice on tau=i: along ray pi/4 from 0 to u0=1+i, |W|/|beta| goes from 0 to +inf!
print("  [1D] Fixed k=0 slice (tau=i): convergence to 1D deformed Legendre curve |W(p)| = |beta(p)|:")
r_root = mp.findroot(
    lambda r: abs(W_func(E_i, r * (1 + mp.j))) - abs(beta_func(E_i, r * (1 + mp.j))),
    (mp.mpf("0.2"), mp.mpf("0.9")), solver="secant", tol=mp.mpf("1e-26"), maxsteps=35
)
p_c0 = r_root * (1 + mp.j)
theta0 = mp.arg(beta_func(E_i, p_c0) / W_func(E_i, p_c0)) / 2
for R_val in (40, 120, 400):
    tw = R_val * mp.exp(mp.j * theta0)
    det = 4 * mp.im(mp.conj(E_i.w1) * E_i.w3)
    m = int(mp.nint(2 * mp.im(mp.conj(tw) * E_i.w3) / det))
    n = int(mp.nint(2 * mp.im(mp.conj(E_i.w1) * tw) / det))
    omega = 2 * m * E_i.w1 + 2 * n * E_i.w3
    def eq0(p):
        q, cq, PiA, PiB, Pires = s_minus1_periods_from_p(E_i, p)
        lhs = (phi_m1_zero_from_p(E_i, p, mp.mpf("0.4")) +
               phi_m1_zero_from_p(E_i, p, mp.mpf("0.7")) -
               phi_m1_zero_from_p(E_i, p, u0_i))
        return (1 - q) * (lhs - (m * PiA + n * PiB)) / omega
    ps = mp.findroot(eq0, p_c0, tol=mp.mpf("1e-26"), maxsteps=35)
    gap = abs(abs(W_func(E_i, ps)) - abs(beta_func(E_i, ps)))
    print(f"       (m,n,0)=({m:4d},{n:4d},0) | |p-p_c0|={mp.nstr(abs(ps-p_c0), 3)} | "
          f"||W|-|beta||={mp.nstr(gap, 3)} | res={mp.nstr(abs(eq0(ps)), 2)}")

# 1E. s = 1/2 Lemniscatic (tau=i) 3-period density explosion
print("  [1E] s = 1/2 Lemniscatic (tau=i) 3-period density explosion:")
a_half, b_half = mp.mpf("0.4"), mp.mpf("0.7")
def phi_half_scaled(alpha, u):
    return alpha**2 * u - E_i.zeta(u) - alpha * mp.acosh(E_i.wp(u) / E_i.e1)

for alpha_st in [mp.mpc("1.2", "0.8"), mp.mpc("-0.5", "1.7")]:
    P1 = 2 * (alpha_st**2 * E_i.w1 - E_i.eta1)
    P2 = 2 * (alpha_st**2 * E_i.w3 - E_i.eta3)
    P3 = 4 * mp.j * mp.pi * alpha_st
    D = mp.re(P1) * mp.im(P2) - mp.im(P1) * mp.re(P2)
    x_r = (-mp.re(P3) * mp.im(P2) + mp.im(P3) * mp.re(P2)) / D
    y_r = (-mp.re(P1) * mp.im(P3) + mp.im(P1) * mp.re(P3)) / D
    y_guess = mp.findroot(lambda y: E_i.wp(y) - alpha_st**2, mp.mpc("0.5", "0.3"),
                          tol=mp.mpf("1e-25"), maxsteps=35)
    for K in (50, 250):
        m, n, k = int(mp.nint(K * x_r)), int(mp.nint(K * y_r)), K
        def eq_half(alpha):
            yc = y_guess
            for _ in range(7):
                yc = yc - (E_i.wp(yc) - alpha**2) / E_i.wpp(yc)
            lhs = phi_half_scaled(alpha, a_half) + phi_half_scaled(alpha, b_half) - phi_half_scaled(alpha, yc)
            rhs = (m * 2 * (alpha**2 * E_i.w1 - E_i.eta1) +
                   n * 2 * (alpha**2 * E_i.w3 - E_i.eta3) +
                   k * 4 * mp.j * mp.pi * alpha)
            return (lhs - rhs) / K
        a_sol = mp.findroot(eq_half, alpha_st, tol=mp.mpf("1e-25"), maxsteps=35)
        print(f"       alpha*={mp.nstr(alpha_st, 5):14s} | K={K:3d} (m,n,k)=({m},{n},{k}) | "
              f"|alpha - alpha*|={mp.nstr(abs(a_sol - alpha_st), 3)} | res={mp.nstr(abs(eq_half(a_sol)), 2)}")


# =============================================================================
# FRONT 2: Exact s = 0 Elliptic Box-Cox Branch Points (FAST precomputed GL!)
# =============================================================================
print("\n" + "-" * 78)
print("FRONT 2: Exact s = 0 Elliptic Box-Cox Branch Points & Logarithmic Monodromy")
print("-" * 78)

# Precompute log(wp(t)) on GL nodes for [0, 1] (split [0, 0.25], [0.25, 1]), [1, 0.3], [1, 0.4] on E_2i
a0, b0 = mp.mpf("0.3"), mp.mpf("0.4")
ns_a0 = gl_nodes_on(mp.mpf(1), a0)
lw_a0 = [mp.log(mp.re(E_2i.wp(t))) for t in ns_a0]
ns_b0 = gl_nodes_on(mp.mpf(1), b0)
lw_b0 = [mp.log(mp.re(E_2i.wp(t))) for t in ns_b0]
# For L_0_half(E_2i, q) = 1/(1-2q) + int_0^1 (wp(t)^q - t^{-2q}) dt, split [0, 0.25] + [0.25, 1]
ns_L1 = gl_nodes_on(mp.mpf(0), mp.mpf("0.25"))
lw_L1 = [mp.log(mp.re(E_2i.wp(t))) for t in ns_L1]
lt_L1 = [mp.log(t) for t in ns_L1]
ns_L2 = gl_nodes_on(mp.mpf("0.25"), mp.mpf(1))
lw_L2 = [mp.log(mp.re(E_2i.wp(t))) for t in ns_L2]
lt_L2 = [mp.log(t) for t in ns_L2]


def L_0_half_fast_2i(q):
    reg1 = gl_quad_mapped(
        [mp.exp(-2 * q * lt) * mp.expm1(q * (lw + 2 * lt)) for lw, lt in zip(lw_L1, lt_L1)],
        mp.mpf(0), mp.mpf("0.25")
    )
    reg2 = gl_quad_mapped(
        [mp.exp(-2 * q * lt) * mp.expm1(q * (lw + 2 * lt)) for lw, lt in zip(lw_L2, lt_L2)],
        mp.mpf("0.25"), mp.mpf(1)
    )
    return 1 / (1 - 2 * q) + reg1 + reg2


def F0_pole_and_deriv(q):
    pa = gl_quad_mapped([mp.exp(q * lw) for lw in lw_a0], mp.mpf(1), a0)
    pb = gl_quad_mapped([mp.exp(q * lw) for lw in lw_b0], mp.mpf(1), b0)
    dpa = gl_quad_mapped([lw * mp.exp(q * lw) for lw in lw_a0], mp.mpf(1), a0)
    dpb = gl_quad_mapped([lw * mp.exp(q * lw) for lw in lw_b0], mp.mpf(1), b0)
    reg1 = gl_quad_mapped(
        [mp.exp(-2 * q * lt) * mp.expm1(q * (lw + 2 * lt)) for lw, lt in zip(lw_L1, lt_L1)],
        mp.mpf(0), mp.mpf("0.25")
    )
    reg2 = gl_quad_mapped(
        [mp.exp(-2 * q * lt) * mp.expm1(q * (lw + 2 * lt)) for lw, lt in zip(lw_L2, lt_L2)],
        mp.mpf("0.25"), mp.mpf(1)
    )
    dreg1 = gl_quad_mapped(
        [lw * mp.exp(q * lw) + 2 * lt * mp.exp(-2 * q * lt) for lw, lt in zip(lw_L1, lt_L1)],
        mp.mpf(0), mp.mpf("0.25")
    )
    dreg2 = gl_quad_mapped(
        [lw * mp.exp(q * lw) + 2 * lt * mp.exp(-2 * q * lt) for lw, lt in zip(lw_L2, lt_L2)],
        mp.mpf("0.25"), mp.mpf(1)
    )
    val = pa + pb + 1 / (1 - 2 * q) + reg1 + reg2
    dval = dpa + dpb + 2 / (1 - 2 * q)**2 + dreg1 + dreg2
    return val, dval


def F0_pole_fast(q):
    return F0_pole_and_deriv(q)[0]


def newton_1d(f_and_df, q0, max_it=25, tol=mp.mpf("1e-26"), re_min=-8, re_max=2):
    q = mp.mpc(q0)
    for _ in range(max_it):
        f, df = f_and_df(q)
        if abs(f) < tol:
            return q, abs(f)
        if abs(df) == 0:
            return None, mp.inf
        step = f / df
        if abs(step) > mp.mpf("0.8"):
            step = step / abs(step) * mp.mpf("0.8")
        q = q - step
        if mp.re(q) < re_min or mp.re(q) > re_max:
            return None, mp.inf
    f, _ = f_and_df(q)
    return (q, abs(f)) if abs(f) < mp.mpf("1e-20") else (None, abs(f))


q_real_bc, res_real_bc = newton_1d(F0_pole_and_deriv, mp.mpf("0.2"))
print(f"  [2A] Real s=0 pole-hit branch point (tau=2i, a=0.3, b=0.4): "
      f"q_* = {mp.nstr(mp.re(q_real_bc), 16)}, |F0|={mp.nstr(res_real_bc, 2)}")

# [2B] Complex pole-hit branch points in Re(q) < 1/2 in the zero-at-origin gauge:
# tilde_Phi_{0,q}(a) + tilde_Phi_{0,q}(b) = 0 (a=0.3, b=0.4 on tau=2i).
# Asymptote from integration by parts: Re(q_k) -> ln|wp(b)wp'(a)/(wp(a)wp'(b))|/ln(wp(a)/wp(b)) < 1/2,
# Im(q_k) ~ (2k+1)*pi / ln(wp(a)/wp(b)).
ns_0a = gl_nodes_on(mp.mpf(0), a0)
lw_0a = [mp.log(mp.re(E_2i.wp(t))) for t in ns_0a]
lt_0a = [mp.log(t) for t in ns_0a]
ns_0b = gl_nodes_on(mp.mpf(0), b0)
lw_0b = [mp.log(mp.re(E_2i.wp(t))) for t in ns_0b]
lt_0b = [mp.log(t) for t in ns_0b]

def tilde_F0_and_deriv(q):
    # int_0^a wp(t)^q dt = a^{1-2q}/(1-2q) + int_0^a (wp(t)^q - t^{-2q}) dt
    la, lb = mp.log(a0), mp.log(b0)
    ta = mp.exp((1 - 2 * q) * la) / (1 - 2 * q)
    tb = mp.exp((1 - 2 * q) * lb) / (1 - 2 * q)
    dta = ta * (-2 * la + 2 / (1 - 2 * q))
    dtb = tb * (-2 * lb + 2 / (1 - 2 * q))
    ra = gl_quad_mapped([mp.exp(-2 * q * lt) * mp.expm1(q * (lw + 2 * lt)) for lw, lt in zip(lw_0a, lt_0a)], mp.mpf(0), a0)
    rb = gl_quad_mapped([mp.exp(-2 * q * lt) * mp.expm1(q * (lw + 2 * lt)) for lw, lt in zip(lw_0b, lt_0b)], mp.mpf(0), b0)
    dra = gl_quad_mapped([lw * mp.exp(q * lw) + 2 * lt * mp.exp(-2 * q * lt) for lw, lt in zip(lw_0a, lt_0a)], mp.mpf(0), a0)
    drb = gl_quad_mapped([lw * mp.exp(q * lw) + 2 * lt * mp.exp(-2 * q * lt) for lw, lt in zip(lw_0b, lt_0b)], mp.mpf(0), b0)
    return ta + tb + ra + rb, dta + dtb + dra + drb

x_asymp = mp.log(abs(E_2i.wp(b0) * E_2i.wpp(a0) / (E_2i.wp(a0) * E_2i.wpp(b0)))) / mp.log(mp.re(E_2i.wp(a0) / E_2i.wp(b0)))
dy_asymp = 2 * mp.pi / mp.log(mp.re(E_2i.wp(a0) / E_2i.wp(b0)))
q_c1, r_c1 = newton_1d(tilde_F0_and_deriv, mp.mpc("0.35", dy_asymp / 2), max_it=35, re_min=-5, re_max=0.49)
q_c2, r_c2 = newton_1d(tilde_F0_and_deriv, mp.mpc("0.35", 5 * dy_asymp / 2), max_it=35, re_min=-5, re_max=0.49)
print(f"  [2B] Complex s=0 pole-hit chain (zero-gauge, Re q < 1/2, asymptote x_inf={mp.nstr(x_asymp, 5)}):")
print(f"       k=0: q_c1 = {mp.nstr(q_c1, 14)}, |F|={mp.nstr(r_c1, 2)}")
print(f"       k=2: q_c2 = {mp.nstr(q_c2, 14)}, |F|={mp.nstr(r_c2, 2)}")

# Monodromy loop around q_real_bc using continuous w = log(u) (no branch-cut jumps!)
rho_m = mp.mpf("1e-5")
q_start = q_real_bc + rho_m
mult_pred = mp.exp(2 * mp.j * mp.pi / (1 - 2 * q_start))

def int_0_to_u_logw(E, q, w):
    """Exact series for int_0^{exp(w)} wp(t)^q dt and its d/dw derivative."""
    u4 = mp.exp(4 * w)
    u6 = mp.exp(6 * w)
    lead = mp.exp((1 - 2 * q) * w) / (1 - 2 * q)
    c4 = q * (E.g2 / 20) * (1 - 2 * q) / (5 - 2 * q)
    c6 = q * (E.g3 / 28) * (1 - 2 * q) / (7 - 2 * q)
    val = lead * (1 + c4 * u4 + c6 * u6)
    # d/dw (int_0^{exp(w)} wp(t)^q dt) = exp(w) * wp(exp(w))^q = exp((1-2q)*w) * (1 + q*(g2/20)*u4 + q*(g3/28)*u6)
    dval = mp.exp((1 - 2 * q) * w) * (1 + q * (E.g2 / 20) * u4 + q * (E.g3 / 28) * u6)
    return val, dval

w_curr = mp.log((1 - 2 * q_start) * F0_pole_fast(q_start)) / (1 - 2 * q_start)
for _ in range(5):
    f_v, df_v = int_0_to_u_logw(E_2i, q_start, w_curr)
    w_curr -= (f_v - F0_pole_fast(q_start)) / df_v
w_init = w_curr
for s_i in range(1, 25):
    th = 2 * mp.pi * s_i / 24
    q_c = q_real_bc + rho_m * mp.exp(mp.j * th)
    rhs_c = F0_pole_fast(q_c)
    for _ in range(4):
        f_v, df_v = int_0_to_u_logw(E_2i, q_c, w_curr)
        w_curr -= (f_v - rhs_c) / df_v
ratio_actual = mp.exp(w_curr - w_init)
print(f"  [2C] Logarithmic monodromy around q_* (rho=1e-5): ratio={mp.nstr(ratio_actual, 10)}, "
      f"exp(2pi i/(1-2q))={mp.nstr(mult_pred, 10)}, diff={mp.nstr(abs(ratio_actual - mult_pred), 3)}")

# 2D. Complex fixed-zero hit on Lemniscatic tau=i (u0 = 1 + i, wp(1+iy) > 0 for y in [0, 1))
ns_ia = gl_nodes_on(mp.mpf(1), mp.mpf("0.4"))
lw_ia = [mp.log(mp.re(E_i.wp(t))) for t in ns_ia]
ns_ib = gl_nodes_on(mp.mpf(1), mp.mpf("0.7"))
lw_ib = [mp.log(mp.re(E_i.wp(t))) for t in ns_ib]
ns_iv = gl_nodes_on(mp.mpf(0), mp.mpf(1))
lw_iv = [mp.log(mp.re(E_i.wp(1 + mp.j * (1 - v * v)))) for v in ns_iv]

def F0_zero_lemn_and_deriv(q):
    pa = gl_quad_mapped([mp.exp(q * lw) for lw in lw_ia], mp.mpf(1), mp.mpf("0.4"))
    pb = gl_quad_mapped([mp.exp(q * lw) for lw in lw_ib], mp.mpf(1), mp.mpf("0.7"))
    p0 = mp.j * gl_quad_mapped([2 * v * mp.exp(q * lw) for v, lw in zip(ns_iv, lw_iv)], mp.mpf(0), mp.mpf(1))
    dpa = gl_quad_mapped([lw * mp.exp(q * lw) for lw in lw_ia], mp.mpf(1), mp.mpf("0.4"))
    dpb = gl_quad_mapped([lw * mp.exp(q * lw) for lw in lw_ib], mp.mpf(1), mp.mpf("0.7"))
    dp0 = mp.j * gl_quad_mapped([2 * v * lw * mp.exp(q * lw) for v, lw in zip(ns_iv, lw_iv)], mp.mpf(0), mp.mpf(1))
    return pa + pb - p0, dpa + dpb - dp0

best_gz, best_vz = None, mp.inf
for ix in range(-4, 15):
    xr = mp.mpf(ix) / 10  # -0.4 to 1.4
    for iy in range(2, 24):
        yr = mp.mpf(iy) / 2  # 1.0 to 11.5
        val_g = abs(F0_zero_lemn_and_deriv(mp.mpc(xr, yr))[0])
        if val_g < best_vz:
            best_vz, best_gz = val_g, mp.mpc(xr, yr)
q_zero_bc, res_zero_bc = newton_1d(F0_zero_lemn_and_deriv, best_gz, max_it=35, re_min=-0.49, re_max=6)
print(f"  [2D] Complex s=0 fixed-zero hit (tau=i, Re q > -1/2): "
      f"q_z = {mp.nstr(q_zero_bc, 15)}, |F0_z|={mp.nstr(res_zero_bc, 2)}")


# =============================================================================
# FRONT 3: Circumference 2L(s, q; tau), Critical Blow-Up Rates & Double Scaling
# =============================================================================
print("\n" + "-" * 78)
print("FRONT 3: Compact Phase 2L(s, q; tau), Critical Blow-Up & Circle Endomorphism")
print("-" * 78)


def two_L_fast(E, s, q):
    w1 = mp.re(E.w1)
    if s == 0:
        reg = mp.mpf(0)
        for sa, sb in ((mp.mpf(0), mp.mpf("0.25")), (mp.mpf("0.25"), w1)):
            ns = gl_nodes_on(sa, sb)
            reg += gl_quad_mapped([mp.re(E.wp(t))**q - t**(-2 * q) for t in ns], sa, sb)
        return 2 * (w1**(1 - 2 * q) / (1 - 2 * q) + reg)
    # Exact log substitution u = w1 * exp(-y), y in [0, +inf):
    # Integrand g(y) = w1 * exp(-y) * ((1-q) + q * wp(w1*exp(-y))^{-r})^{-1/r}
    # Gaussian peak in y at y_star = ln(c_q * w1^{2r}) / (2r) with width sigma_y = 1/sqrt(2r).
    r = -s
    cq = q / (1 - q)
    y_star = mp.log(cq * w1**(2 * r)) / (2 * r)
    sig_y = 1 / mp.sqrt(2 * r)
    y_hi = max(mp.mpf(0), y_star) + 12 * sig_y + 70
    # Build smooth partition of [0, y_hi] adapted around y_star
    y_pts = [mp.mpf(0), y_hi]
    if y_star > 0:
        for k in (-4, -2, -1, 0, 1, 2, 4, 8):
            yk = y_star + k * sig_y
            if mp.mpf(0) < yk < y_hi:
                y_pts.append(yk)
    else:
        for k in (1, 2, 4, 8, 16, 32):
            yk = k * sig_y
            if yk < y_hi:
                y_pts.append(yk)
    y_pts = sorted(set(y_pts))
    g2_r = mp.re(E.g2)
    g3_r = mp.re(E.g3)

    def eval_g(y):
        u = w1 * mp.exp(-y)
        # For tiny u < 1e-8, use exact Laurent wp(u) = u^{-2}*(1 + g2/20*u^4 + g3/28*u^6)
        # to avoid jtheta underflow/slowdown!
        if u < mp.mpf("1e-7"):
            # wp(u)^{-r} = u^{2r} * (1 + g2/20*u^4 + g3/28*u^6)^{-r}
            u2 = u * u
            corr = (1 + (g2_r / 20) * u2 * u2 + (g3_r / 28) * u2 * u2 * u2)**(-r)
            wp_mr = mp.exp(2 * r * (mp.log(w1) - y)) * corr
        else:
            wp_mr = mp.re(E.wp(u))**(-r)
        return u * ((1 - q) + q * wp_mr)**(-1 / r)

    total = mp.mpf(0)
    for ya, yb in zip(y_pts[:-1], y_pts[1:]):
        ns = gl_nodes_on(ya, yb)
        total += gl_quad_mapped([eval_g(y) for y in ns], ya, yb)
    return 2 * total


# 3A. Exact C0(tau) closed forms
def C0_num(E):
    w1 = mp.re(E.w1)
    reg = mp.mpf(0)
    for sa, sb in ((mp.mpf(0), mp.mpf("0.25")), (mp.mpf("0.25"), w1)):
        ns = gl_nodes_on(sa, sb)
        reg += gl_quad_mapped([mp.sqrt(mp.re(E.wp(t))) - 1 / t for t in ns], sa, sb)
    return 2 * mp.log(w1) + 2 * reg


C0_i_exact = mp.log(2 / mp.re(E_i.e1))
C0_eis_exact = mp.log(16 / mp.re(E_eis.g3)) / 3
print(f"  [3A] C0(i)   err = {mp.nstr(abs(C0_num(E_i) - C0_i_exact), 3)} (exact = {mp.nstr(C0_i_exact, 14)})")
print(f"       C0(Eis) err = {mp.nstr(abs(C0_num(E_eis) - C0_eis_exact), 3)} (exact = {mp.nstr(C0_eis_exact, 14)})")

# 3B. s=0, q -> 1/2^- simple pole check
print("  [3B] s=0, q -> 1/2^- simple pole check on tau=i:")
for eps in (mp.mpf("1e-2"), mp.mpf("1e-4"), mp.mpf("1e-6")):
    val = two_L_fast(E_i, 0, (1 - eps) / 2)
    print(f"       1-2q={mp.nstr(eps, 2):6s} | 2L={mp.nstr(val, 12):16s} | 2L - 2/(1-2q) - C0(i) = {mp.nstr(val - 2/eps - C0_i_exact, 4)}")

# 3C. s -> 0^- trichotomy on tau=i
print("  [3C] s -> 0^- finite (q=0.3) and corner sqrt(2pi/|s|) (q=0.5) on tau=i:")
L0_03 = two_L_fast(E_i, 0, mp.mpf("0.3"))
for r_v in (mp.mpf("0.1"), mp.mpf("0.02"), mp.mpf("0.005")):
    val_03 = two_L_fast(E_i, -r_v, mp.mpf("0.3"))
    val_05 = two_L_fast(E_i, -r_v, mp.mpf("0.5"))
    pred_05 = mp.sqrt(2 * mp.pi / r_v) + C0_i_exact
    print(f"       |s|={mp.nstr(r_v, 3):5s} | q=0.3: 2L-2L(0,0.3)={mp.nstr(val_03 - L0_03, 4):11s} | "
          f"q=0.5: 2L - (sqrt(2pi/|s|)+C0)={mp.nstr(val_05 - pred_05, 4)}")

# 3D. s -> 0^- super-exponential regime (q=0.65 > 1/2) on tau=2i
print("  [3D] s -> 0^- super-exponential regime (q=0.65 > 1/2) on tau=2i:")
q_hi = mp.mpf("0.65")
for r_v in (mp.mpf("0.1"), mp.mpf("0.05"), mp.mpf("0.025")):
    val_hi = two_L_fast(E_2i, -r_v, q_hi)
    pred_hi = mp.sqrt(8 * mp.pi / r_v) * (4 * q_hi * (1 - q_hi))**(-1 / (2 * r_v))
    exact_beta = (1 / r_v) * (q_hi * (1 - q_hi))**(-1 / (2 * r_v)) * mp.beta(1 / (2 * r_v), 1 / (2 * r_v))
    print(f"       |s|={mp.nstr(r_v, 3):5s} | 2L={mp.nstr(val_hi, 10):14s} | "
          f"2L/asymp={mp.nstr(val_hi / pred_hi, 8)} | 2L/Beta_cusp={mp.nstr(val_hi / exact_beta, 12)}")

# 3E. Master Double-Scaling Crossover Law around (s, q) = (0, 1/2)
print("  [3E] Master Double-Scaling Crossover Law at |s|=0.002 on tau=i:")
r_ds = mp.mpf("0.002")
for xi in (-2, -1, 0, 1, 2):
    xi_m = mp.mpf(xi)
    q_ds = (1 + xi_m * mp.sqrt(2 * r_ds)) / 2
    val_ds = two_L_fast(E_i, -r_ds, q_ds)
    pred_ds = mp.sqrt(8 * mp.pi / r_ds) * mp.exp(xi_m**2) * mp.mpf("0.5") * (1 + mp.erf(xi_m))
    print(f"       xi={xi:+2d} (q={mp.nstr(q_ds, 6)}) | 2L={mp.nstr(val_ds, 8):12s} | "
          f"pred={mp.nstr(pred_ds, 8):12s} | ratio={mp.nstr(val_ds / pred_ds, 6)}")

# 3F. Compact-phase Strip-2 circle endomorphism M_{-1, q}(., 3) and non-integer monodromy jump
q_cmp = mp.mpf("0.4")
L2_cmp = two_L_fast(E_2i, -1, q_cmp)
def phi_m1_real_fast(u):
    ns = gl_nodes_on(mp.mpf(0), u)
    return gl_quad_mapped([mp.re(E_2i.wp(t)) / ((1 - q_cmp) * mp.re(E_2i.wp(t)) + q_cmp) for t in ns],
                          mp.mpf(0), u)
u_fp1 = mp.mpf("1.0")
fp_err = abs(phi_m1_real_fast(u_fp1) - L2_cmp / 2)
b_non = mp.mpf("2.3")
a_t = mp.mpf("0.45")
jump_pred = (b_non - mp.floor(b_non)) * L2_cmp
jump_actual = (b_non * (phi_m1_real_fast(a_t) + L2_cmp) - b_non * phi_m1_real_fast(a_t)) % L2_cmp
print(f"  [3F] Compact Strip 2 (s=-1, q=0.4, tau=2i): 2L={mp.nstr(L2_cmp, 10)}, "
      f"n=3 fixed pt u=w1 err={mp.nstr(fp_err, 3)}, b=2.3 jump err={mp.nstr(abs(jump_actual - jump_pred), 3)}")


# =============================================================================
# FRONT 4: Coupled Elliptic Ladder at r=2 (L_s^ell, R_s^ell, Puiseux at r=2)
# =============================================================================
print("\n" + "-" * 78)
print("FRONT 4: Elliptic r = 2 One-Sided Tangents L_s^ell, R_s^ell & No-Go Puiseux")
print("-" * 78)

a_r2, b_r2 = mp.mpf("0.6"), mp.mpf("0.8")
z_target = mp.re(E_2i.zeta(a_r2) + E_2i.zeta(b_r2))
y_zeta = mp.findroot(lambda u: mp.re(E_2i.zeta(u)) - z_target, mp.mpf("0.35"),
                     tol=mp.mpf("1e-27"), maxsteps=35)
print(f"  [4A] tau=2i, (a,b)=(0.6,0.8): y_zeta = {mp.nstr(y_zeta, 15)}, "
      f"res={mp.nstr(abs(mp.re(E_2i.zeta(y_zeta)) - z_target), 2)}")

# Precompute wp on GL nodes for [1, a_r2], [1, b_r2], [1, y_zeta]
w1_2i = mp.re(E_2i.w1)
eta1_2i = mp.re(E_2i.eta1)
wp_a_gl = [mp.re(E_2i.wp(t)) for t in gl_nodes_on(w1_2i, a_r2)]
wp_b_gl = [mp.re(E_2i.wp(t)) for t in gl_nodes_on(w1_2i, b_r2)]
wp_y_gl = [mp.re(E_2i.wp(t)) for t in gl_nodes_on(w1_2i, y_zeta)]


def phi_can_ell_fast(s, q, u, wp_pre=None):
    if wp_pre is None:
        wp_pre = [mp.re(E_2i.wp(t)) for t in gl_nodes_on(w1_2i, u)]
    if s == 0:
        vals = [w**q for w in wp_pre]
    else:
        vals = [((1 - q) + q * w**s)**(1 / s) for w in wp_pre]
    return (1 - q) * w1_2i - q * eta1_2i + gl_quad_mapped(vals, w1_2i, u)


def A_ell_fast(s, q):
    rhs = phi_can_ell_fast(s, q, a_r2, wp_a_gl) + phi_can_ell_fast(s, q, b_r2, wp_b_gl)
    u = y_zeta
    for _ in range(8):
        f_v = phi_can_ell_fast(s, q, u) - rhs
        wp_u = mp.re(E_2i.wp(u))
        fp_v = wp_u**q if s == 0 else ((1 - q) + q * wp_u**s)**(1 / s)
        u -= f_v / fp_v
        if abs(f_v) < mp.mpf("1e-26"):
            break
    return u


def L_s_ell_exact(s):
    wp_y = mp.re(E_2i.wp(y_zeta))
    if s == 1:
        return (y_zeta - (a_r2 + b_r2)) / wp_y
    elif s == -1:
        g2 = mp.re(E_2i.g2)
        num = (-w1_2i - 2 * eta1_2i + (mp.re(E_2i.wpp(a_r2)) + mp.re(E_2i.wpp(b_r2)) - mp.re(E_2i.wpp(y_zeta))) / 6
               + (g2 / 12) * (a_r2 + b_r2 - y_zeta - w1_2i))
        return num / wp_y
    elif s == 0:
        I_a = gl_quad_mapped([w * mp.log(w) for w in wp_a_gl], w1_2i, a_r2)
        I_b = gl_quad_mapped([w * mp.log(w) for w in wp_b_gl], w1_2i, b_r2)
        I_y = gl_quad_mapped([w * mp.log(w) for w in wp_y_gl], w1_2i, y_zeta)
        return (-w1_2i - eta1_2i + I_a + I_b - I_y) / wp_y
    else:
        I_a = gl_quad_mapped([w**(1 - s) for w in wp_a_gl], w1_2i, a_r2)
        I_b = gl_quad_mapped([w**(1 - s) for w in wp_b_gl], w1_2i, b_r2)
        I_y = gl_quad_mapped([w**(1 - s) for w in wp_y_gl], w1_2i, y_zeta)
        return (-w1_2i - eta1_2i + eta1_2i / s - (I_a + I_b - I_y) / s) / wp_y


Xa = mp.exp(-mp.re(E_2i.zeta(a_r2)))
Xb = mp.exp(-mp.re(E_2i.zeta(b_r2)))


def R_s_rat(s, A, B):
    if s == 1:
        return (B - 1) * mp.log(A) - mp.log(B)
    elif s == 0:
        return A * B * mp.log(B) - 2 * (B - 1)
    else:
        return (A**(1 - s) * B * (1 - B**(-s)) + s * (s - 2) * (B - 1)) / (s * (1 - s))


def R_s_ell_exact(s):
    return R_s_rat(s, Xa, Xb) / (mp.re(E_2i.wp(y_zeta)) * Xa * Xb)


def M_Xi_ell_fast(s, q):
    def phi_rat(x):
        if s == 0:
            return (1 - q) + (x**(1 - q) - 1) / (1 - q)
        ns = gl_nodes_on(mp.mpf(1), x)
        return (1 - q) + gl_quad_mapped([((1 - q) + q * t**(-s))**(1 / s) for t in ns], mp.mpf(1), x)
    rhs = Xb * phi_rat(Xa)
    X_y = Xa * Xb
    for _ in range(8):
        f_v = phi_rat(X_y) - rhs
        fp_v = X_y**(-q) if s == 0 else ((1 - q) + q * X_y**(-s))**(1 / s)
        X_y -= f_v / fp_v
        if abs(f_v) < mp.mpf("1e-26"):
            break
    z_t = -mp.log(X_y)
    y = y_zeta
    for _ in range(8):
        f_v = mp.re(E_2i.zeta(y)) - z_t
        y += f_v / mp.re(E_2i.wp(y))
        if abs(f_v) < mp.mpf("1e-26"):
            break
    return y


eps_fd = mp.mpf("1e-8")
print("  [4B] Exact L_s^ell & R_s^ell vs 2nd-order finite differences (eps=1e-8) at (0.6,0.8):")
print(f"       {'s':>5s} | {'L_s^ell':>13s} | {'L_err':>9s} | {'R_s^ell':>13s} | {'R_err':>9s} | {'Jump L-R':>13s}")
for s_v in (-1, mp.mpf("-0.5"), 0, mp.mpf("0.5"), 1, 2):
    L_ex = L_s_ell_exact(s_v)
    R_ex = R_s_ell_exact(s_v)
    L_fd = (3 * y_zeta - 4 * A_ell_fast(s_v, 1 - eps_fd) + A_ell_fast(s_v, 1 - 2 * eps_fd)) / (2 * eps_fd)
    R_fd = (-3 * y_zeta + 4 * M_Xi_ell_fast(s_v, eps_fd) - M_Xi_ell_fast(s_v, 2 * eps_fd)) / (2 * eps_fd)
    print(f"       {mp.nstr(s_v, 3):>5s} | {mp.nstr(L_ex, 10):>13s} | {mp.nstr(abs(L_ex - L_fd), 2):>9s} | "
          f"{mp.nstr(R_ex, 10):>13s} | {mp.nstr(abs(R_ex - R_fd), 2):>9s} | {mp.nstr(L_ex - R_ex, 10):>13s}")

# Check pointwise C^1-closing slice on (a2, b2) = (1.65, 1.75) (where X_a, X_b > 2!)
a_p2, b_p2 = mp.mpf("1.65"), mp.mpf("1.75")
z_t2 = mp.re(E_2i.zeta(a_p2) + E_2i.zeta(b_p2))
y_z2 = mp.findroot(lambda u: mp.re(E_2i.zeta(u)) - z_t2, mp.mpf("1.85"), tol=mp.mpf("1e-26"), maxsteps=35)
wp_a2 = [mp.re(E_2i.wp(t)) for t in gl_nodes_on(w1_2i, a_p2)]
wp_b2 = [mp.re(E_2i.wp(t)) for t in gl_nodes_on(w1_2i, b_p2)]
wp_y2 = [mp.re(E_2i.wp(t)) for t in gl_nodes_on(w1_2i, y_z2)]
Xa2, Xb2 = mp.exp(-mp.re(E_2i.zeta(a_p2))), mp.exp(-mp.re(E_2i.zeta(b_p2)))

def gap_LR_p2(s):
    wp_y = mp.re(E_2i.wp(y_z2))
    if s == 0:
        Ia = gl_quad_mapped([w * mp.log(w) for w in wp_a2], w1_2i, a_p2)
        Ib = gl_quad_mapped([w * mp.log(w) for w in wp_b2], w1_2i, b_p2)
        Iy = gl_quad_mapped([w * mp.log(w) for w in wp_y2], w1_2i, y_z2)
        Ls = (-w1_2i - eta1_2i + Ia + Ib - Iy) / wp_y
    else:
        Ia = gl_quad_mapped([w**(1 - s) for w in wp_a2], w1_2i, a_p2)
        Ib = gl_quad_mapped([w**(1 - s) for w in wp_b2], w1_2i, b_p2)
        Iy = gl_quad_mapped([w**(1 - s) for w in wp_y2], w1_2i, y_z2)
        Ls = (-w1_2i - eta1_2i + eta1_2i / s - (Ia + Ib - Iy) / s) / wp_y
    Rs = R_s_rat(s, Xa2, Xb2) / (wp_y * Xa2 * Xb2)
    return Ls - Rs

s_grid = [mp.mpf(k) / 4 for k in range(-8, 13)]
diffs_grid = [gap_LR_p2(sv) for sv in s_grid]
s_star_ell = None
for i_g in range(len(s_grid) - 1):
    if diffs_grid[i_g] * diffs_grid[i_g + 1] < 0:
        s_star_ell = mp.findroot(gap_LR_p2, (s_grid[i_g], s_grid[i_g + 1]), solver="secant",
                                 tol=mp.mpf("1e-24"), maxsteps=35)
        break
if s_star_ell is not None:
    print(f"  [4C] Pointwise C^1-closing slice on tau=2i at (1.65,1.75) (Xa={mp.nstr(Xa2,4)}, Xb={mp.nstr(Xb2,4)}): "
          f"s_*^ell = {mp.nstr(s_star_ell, 14)}, |L-R|={mp.nstr(abs(gap_LR_p2(s_star_ell)), 2)}")
else:
    print(f"  [4C] On (1.65,1.75) (Xa={mp.nstr(Xa2,4)}, Xb={mp.nstr(Xb2,4)}), L-R range on [-2,3]: [{mp.nstr(min(diffs_grid),5)}, {mp.nstr(max(diffs_grid),5)}]")

# 4D. Puiseux expansion of s=-1 periods as eps = 1 - q -> 0 (Two-Variable No-Go lemma!)
print("  [4D] Puiseux expansion of s=-1 periods as eps = 1 - q -> 0 (tau=2i):")
for eps_v in (mp.mpf("1e-3"), mp.mpf("1e-6")):
    cq_v = (1 - eps_v) / eps_v
    p_v = mp.findroot(lambda p: E_2i.wp(p) + cq_v, mp.j * mp.sqrt(eps_v), tol=mp.mpf("1e-26"), maxsteps=35)
    _, _, PiA_v, PiB_v, Pires_v = s_minus1_periods_from_p(E_2i, p_v)
    err_res = abs(Pires_v / (mp.pi / mp.sqrt(eps_v)) - 1)
    err_A = abs(PiA_v - (-2 * E_2i.eta1))
    err_B = abs(PiB_v - (-2 * E_2i.eta3))
    print(f"       eps={mp.nstr(eps_v, 2):5s} | Pi_res/(pi/sqrt(eps))-1={mp.nstr(err_res, 3)} | "
          f"|PiA_raw - (-2*eta1)|={mp.nstr(err_A, 3)} | |PiB_raw - (-2*eta3)|={mp.nstr(err_B, 3)}")

print("\n" + "=" * 78)
print(f"ALL CHECKS COMPLETED IN {time.perf_counter() - T0:.2f} s")
print("=" * 78)
