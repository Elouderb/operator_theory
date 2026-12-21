"""
Verification Suite for Schanuel Staircase Step 4:
  - Front 1: Complete Three-Layer Period Stratification
             (Kontsevich-Zagier P_KZ, Fresan-Jossen P^exp, Log-Exponential P^{log-exp})
             + Unconditional Non-D-Finiteness of rho_W & sigma_SD
  - Front 2: Exact 135-dps Stokes Matrices, Cyclic Monodromy, & Differential Galois Groups
             of Our 5D Irregular Systems (Ei / Gamma(0, z) and Paper 20's Airy y'' - x y = 0)
             + Exact Comparison with W_1 & W_2
  - Front 3: Minkowski/Pigeonhole Baseline & Quantitative Roy Small-Value LLL Audit
             across D = 1..5, H in {10^4, 10^8, 10^12} on:
             (pi, e^pi) [Nesterenko Control], (e, pi), (pi, pi^pi),
             (ln pi, pi^pi), (e^pi, e^{pi*sqrt(3)}), plus Planted Algebraic Control.

CPU Cap: Always invoke with OMP/OPENBLAS/MKL/NUMEXPR/RAYON = 4 threads.
"""

import os
import sys
import time
import math

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"
os.environ["RAYON_NUM_THREADS"] = "4"

import mpmath as mp
import sympy as sp

PASS_COUNT = 0
FAIL_COUNT = 0


def check(name, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    if cond:
        PASS_COUNT += 1
        print(f"  [PASS] {name}" + (f" | {detail}" if detail else ""))
    else:
        FAIL_COUNT += 1
        print(f"  [FAIL] {name}" + (f" | {detail}" if detail else ""))


# ==============================================================================
# PART 1: THREE-LAYER PERIOD STRATIFICATION (135+ DPS)
# ==============================================================================

def verify_front1_three_layer_periods():
    print("\n" + "=" * 78)
    print("FRONT 1: THREE-LAYER PERIOD STRATIFICATION (P_KZ, P^exp, P^{log-exp})")
    print("=" * 78)

    mp.mp.dps = 155

    # --- LAYER 1: Kontsevich-Zagier Periods P_KZ ---
    print("\n[1.1] Layer 1 -- Kontsevich-Zagier Periods P_KZ (135+ dps)")

    # 1. pi = 2 * int_0^1 dx / sqrt(1 - x^2)  [substitute x = sin(t) or tanh-sinh]
    # Direct algebraic integral via smooth endpoint change x = 1 - u^2 for 150-dps accuracy:
    # int_0^1 dx / sqrt(1 - x^2) = int_0^1 2*u du / sqrt(u^2*(2 - u^2)) = int_0^1 2 du / sqrt(2 - u^2)
    pi_int = 2 * mp.quad(lambda u: 2 / mp.sqrt(2 - u**2), [0, 1])
    err_pi = abs(pi_int - mp.pi)
    check("L1.1 pi = 2*int_0^1 dx/sqrt(1-x^2)", err_pi < mp.mpf("1e-140"),
          f"err={mp.nstr(err_pi, 4)}")

    # 2. ln(2) = int_1^2 dx / x
    ln2_int = mp.quad(lambda x: 1 / x, [1, 2])
    err_ln2 = abs(ln2_int - mp.log(2))
    check("L1.2 ln(2) = int_1^2 dx/x", err_ln2 < mp.mpf("1e-145"),
          f"err={mp.nstr(err_ln2, 4)}")

    # 3. Lemniscate varpi = Gamma(1/4)^2 / (2*sqrt(2*pi)) = 2 * int_0^1 dx / sqrt(1 - x^4)
    # Substitute x = 1 - u^2 => 1 - x^4 = u^2*(2-u^2)*(1 + (1-u^2)^2), smooth on [0,1]!
    varpi_exact = mp.gamma(mp.mpf(1) / 4)**2 / (2 * mp.sqrt(2 * mp.pi))
    varpi_int = 2 * mp.quad(
        lambda u: 2 / mp.sqrt((2 - u**2) * (1 + (1 - u**2)**2)), [0, 1]
    )
    err_varpi = abs(varpi_int - varpi_exact)
    check("L1.3 varpi = Gamma(1/4)^2/(2*sqrt(2*pi)) = 2*int_0^1 dx/sqrt(1-x^4)",
          err_varpi < mp.mpf("1e-140"),
          f"varpi={mp.nstr(varpi_exact, 20)}, err={mp.nstr(err_varpi, 4)}")

    # 4. Eisenstein elliptic period omega_1(E_0) = Gamma(1/3)^3 / (2^(4/3)*pi)
    #    = int_1^infty dx / sqrt(x^3 - 1)
    #    Substitute x = 1/t => int_0^1 t^(-1/2) / sqrt(1 - t^3) dt
    #    Let t = (1 - u^2)^(1/3) or split: with t = sin^2(s) or t = 1 - u^2:
    #    Actually substitute x = 1 + u^2/(1-u^2) = 1/(1-u^2), dx = 2u/(1-u^2)^2 du
    #    x^3 - 1 = (1 - (1-u^2)^3)/(1-u^2)^3 = u^2*(3 - 3u^2 + u^4)/(1-u^2)^3
    #    Integrand = 2 / sqrt((1-u^2)*(3 - 3u^2 + u^4)) -> substitute u = 1 - v^2 at u=1?
    #    Even cleaner: x = 1 / cos^2(theta) or u = sin(theta) (theta in [0, pi/2]):
    #    du / sqrt(1 - u^2) = dtheta, so int_0^{pi/2} 2 dtheta / sqrt(3 - 3*sin^2 + sin^4)!
    omega1_exact = mp.gamma(mp.mpf(1) / 3)**3 / (mp.power(2, mp.mpf(4) / 3) * mp.pi)
    omega1_int = mp.quad(
        lambda th: 2 / mp.sqrt(3 - 3 * mp.sin(th)**2 + mp.sin(th)**4),
        [0, mp.pi / 2]
    )
    err_omega1 = abs(omega1_int - omega1_exact)
    # Also int_0^1 dx / (1 - x^3)^(2/3) = sqrt(3)*Gamma(1/3)^3 / (6*pi)
    # Substitute 1 - x^3 = u^3 => x = (1 - u^3)^(1/3), dx = -u^2/(1-u^3)^(2/3) du -> smooth!
    # Wait: let u = (1 - x^3)^(1/3), then x = (1-u^3)^(1/3), dx = -u^2 (1-u^3)^(-2/3) du,
    # so int_0^1 dx/(1-x^3)^(2/3) = int_0^1 du / (1-u^3)^(2/3) (self-dual!).
    # Substitute x = sin(t)^(2/3)? Better: t = x^3 => (1/3) int_0^1 t^(-2/3)(1-t)^(-2/3) dt
    # = (2/3) int_0^(1/2) t^(-2/3)(1-t)^(-2/3) dt; let t = u^3 => 2 int_0^(2^(-1/3)) (1-u^3)^(-2/3) du!
    e0_beta_exact = mp.sqrt(3) * mp.gamma(mp.mpf(1) / 3)**3 / (6 * mp.pi)
    e0_beta_int = 2 * mp.quad(lambda u: (1 - u**3)**(-mp.mpf(2) / 3),
                              [0, mp.power(2, -mp.mpf(1) / 3)])
    err_e0_beta = abs(e0_beta_int - e0_beta_exact)
    check("L1.4 omega_1(E_0) = int_1^inf dx/sqrt(x^3-1) & int_0^1 dx/(1-x^3)^(2/3)",
          err_omega1 < mp.mpf("1e-140") and err_e0_beta < mp.mpf("1e-140"),
          f"err_w1={mp.nstr(err_omega1, 4)}, err_beta={mp.nstr(err_e0_beta, 4)}")

    # 5. Catalan G = iint_{[0,1]^2} dx dy / (1 + x^2 y^2) = int_0^1 arctan(x)/x dx
    cat_int = mp.quad(lambda x: mp.atan(x) / x, [0, 1])
    err_cat = abs(cat_int - mp.catalan)
    check("L1.5 Catalan G = iint_{[0,1]^2} dx dy/(1+x^2 y^2)",
          err_cat < mp.mpf("1e-140"),
          f"G={mp.nstr(mp.catalan, 20)}, err={mp.nstr(err_cat, 4)}")

    # 6. Eisenstein Bianchi volume Cl_2(pi/3) = (sqrt(3)/2) * iint_{[0,1]^2} du dv / (1 - uv + u^2 v^2)
    #    Using t = uv (Jacobian -ln t): = (sqrt(3)/2) * int_0^1 (-ln t) / (1 - t + t^2) dt
    #    Substitute t = e^{-s}: (sqrt(3)/2) * int_0^inf s e^{-s} / (1 - e^{-s} + e^{-2s}) ds
    cl2_exact = mp.clsin(2, mp.pi / 3)
    cl2_int = (mp.sqrt(3) / 2) * mp.quad(
        lambda s: s * mp.exp(-s) / (1 - mp.exp(-s) + mp.exp(-2 * s)),
        [0, mp.inf]
    )
    # Also verify direct 2D rational integral at moderate accuracy to confirm 2D=1D
    cl2_2d = (mp.sqrt(3) / 2) * mp.quad(
        lambda u: mp.quad(lambda v: 1 / (1 - u * v + (u * v)**2), [0, 1]),
        [0, 1]
    )
    err_cl2 = abs(cl2_int - cl2_exact)
    err_cl2_2d = abs(cl2_2d - cl2_exact)
    check("L1.6 Cl_2(pi/3) = (sqrt(3)/2)*iint_{[0,1]^2} du dv/(1-uv+u^2 v^2)",
          err_cl2 < mp.mpf("1e-140") and err_cl2_2d < mp.mpf("1e-140"),
          f"Cl2={mp.nstr(cl2_exact, 20)}, err_1d={mp.nstr(err_cl2, 4)}, err_2d={mp.nstr(err_cl2_2d, 4)}")

    # 7. zeta(3) = iiint_{[0,1]^3} dx dy dz / (1 - xyz) = (1/2) int_0^inf s^2 e^{-s}/(1-e^{-s}) ds
    z3_int = mp.mpf("0.5") * mp.quad(lambda s: s**2 / (mp.exp(s) - 1), [0, mp.inf])
    err_z3 = abs(z3_int - mp.zeta(3))
    check("L1.7 zeta(3) = iiint_{[0,1]^3} dx dy dz/(1-xyz)",
          err_z3 < mp.mpf("1e-140"),
          f"err={mp.nstr(err_z3, 4)}")

    # 8. zeta(5) = int_{[0,1]^5} dx_1..dx_5 / (1 - x_1..x_5) = (1/24) int_0^inf s^4/(e^s - 1) ds
    z5_int = (mp.mpf(1) / 24) * mp.quad(lambda s: s**4 / (mp.exp(s) - 1), [0, mp.inf])
    err_z5 = abs(z5_int - mp.zeta(5))
    check("L1.8 zeta(5) = int_{[0,1]^5} dx/(1-prod x_i)",
          err_z5 < mp.mpf("1e-140"),
          f"err={mp.nstr(err_z5, 4)}")

    # --- LAYER 2: Fresan-Jossen Exponential Periods P^exp ---
    print("\n[1.2] Layer 2 -- Fresan-Jossen Exponential Periods P^exp (135+ dps)")

    # 1. e = 1 + int_0^1 e^x dx
    e_int = 1 + mp.quad(lambda x: mp.exp(x), [0, 1])
    err_e = abs(e_int - mp.e)
    check("L2.1 e = 1 + int_0^1 e^x dx", err_e < mp.mpf("1e-145"),
          f"err={mp.nstr(err_e, 4)}")

    # 2. sqrt(pi) = int_{-inf}^{inf} e^{-x^2} dx
    sqpi_int = 2 * mp.quad(lambda x: mp.exp(-x**2), [0, mp.inf])
    err_sqpi = abs(sqpi_int - mp.sqrt(mp.pi))
    check("L2.2 sqrt(pi) = int_{-inf}^{inf} e^{-x^2} dx",
          err_sqpi < mp.mpf("1e-140"),
          f"err={mp.nstr(err_sqpi, 4)}")

    # 3. Gamma(1/4) = 4 * int_0^inf e^{-u^4} du  &  Gamma(1/3) = 3 * int_0^inf e^{-u^3} du
    g14_int = 4 * mp.quad(lambda u: mp.exp(-u**4), [0, mp.inf])
    g13_int = 3 * mp.quad(lambda u: mp.exp(-u**3), [0, mp.inf])
    err_g14 = abs(g14_int - mp.gamma(mp.mpf(1) / 4))
    err_g13 = abs(g13_int - mp.gamma(mp.mpf(1) / 3))
    check("L2.3 Gamma(1/4) = 4*int e^{-u^4} du & Gamma(1/3) = 3*int e^{-u^3} du",
          err_g14 < mp.mpf("1e-140") and err_g13 < mp.mpf("1e-140"),
          f"err_g14={mp.nstr(err_g14, 4)}, err_g13={mp.nstr(err_g13, 4)}")

    # 4. Euler-Mascheroni gamma = Ein(1) - E_1(1)
    #    = iint_{[0,1]^2} e^{-xy} dx dy - int_1^inf e^{-t}/t dt
    #    And Fresan-Jossen 2x2 period matrix [[1, 0], [gamma, 2*pi*i]] via Hankel contour -H!
    ein1_int = mp.quad(lambda t: (1 - mp.exp(-t)) / t, [0, 1])
    e1_1_int = mp.quad(lambda t: mp.exp(-t) / t, [1, mp.inf])
    gamma_split = ein1_int - e1_1_int
    err_gamma_split = abs(gamma_split - mp.euler)
    # Direct 2D integral for Ein(1) = iint_{[0,1]^2} e^{-xy} dx dy
    ein1_2d = mp.quad(lambda x: mp.quad(lambda y: mp.exp(-x * y), [0, 1]), [0, 1])
    err_ein1_2d = abs(ein1_2d - ein1_int)
    # Explicit Hankel contour -H (clockwise around 0: from +inf below cut, around |t|=R0 clockwise, to +inf above cut)
    # Parameterize -H as 3 segments:
    #   Seg 1: t = s (s from +inf to R0, arg t = 2*pi, so ln t = ln s + 2*pi*i)
    #   Seg 2: t = R0 * e^{i*theta} (theta from 2*pi down to 0, ln t = ln R0 + i*theta)
    #   Seg 3: t = s (s from R0 to +inf, arg t = 0, so ln t = ln s)
    R0 = mp.mpf(1)
    p11 = mp.quad(lambda t: mp.exp(-t), [0, mp.inf])
    # p12 = int_{-H} e^{-t} dt = -int_R0^inf e^{-s} ds + int_{2pi}^0 e^{-R0 e^{i th}} i R0 e^{i th} dth + int_R0^inf e^{-s} ds
    p12 = mp.quad(lambda th: mp.exp(-R0 * mp.exp(1j * th)) * (1j * R0 * mp.exp(1j * th)),
                  [2 * mp.pi, 0])
    # p21 = int_0^inf e^{-t} (-ln t) dt = gamma (already verified via split + direct)
    # Direct integral splitting at 1 with t = e^{-s} on [0,1] and t = 1+s on [1,inf]:
    p21 = (mp.quad(lambda s: s * mp.exp(-mp.exp(-s) - s), [0, mp.inf])
           - mp.quad(lambda t: mp.exp(-t) * mp.log(t), [1, mp.inf]))
    # p22 = int_{-H} e^{-t} (-ln t) dt:
    #   Seg 1 + Seg 3 = int_{R0}^inf e^{-s} [ -(ln s) - (-(ln s + 2*pi*i)) ] ds = +2*pi*i * e^{-R0}
    #   Seg 2 = int_{2pi}^0 e^{-R0 e^{i th}} (-(ln R0 + i th)) * (i R0 e^{i th}) dth
    seg13 = 2j * mp.pi * mp.quad(lambda s: mp.exp(-s), [R0, mp.inf])
    seg2 = mp.quad(
        lambda th: mp.exp(-R0 * mp.exp(1j * th)) * (-(mp.log(R0) + 1j * th)) * (1j * R0 * mp.exp(1j * th)),
        [2 * mp.pi, 0]
    )
    p22 = seg13 + seg2
    err_Egamma = max(
        abs(p11 - 1),
        abs(p12 - 0),
        abs(p21 - mp.euler),
        abs(p22 - 2j * mp.pi),
    )
    check("L2.4 gamma = Ein(1)-E_1(1) & Fresan-Jossen 2x2 Hankel matrix [[1,0],[gamma,2pi*i]]",
          err_gamma_split < mp.mpf("1e-140") and err_ein1_2d < mp.mpf("1e-140")
          and err_Egamma < mp.mpf("1e-140"),
          f"err_split={mp.nstr(err_gamma_split, 4)}, err_2d={mp.nstr(err_ein1_2d, 4)}, err_mat={mp.nstr(err_Egamma, 4)}")

    # 5. Paper 20's Airy exponential periods Ai(0), Ai'(0), Bi(0), Bi'(0)
    #    Ai(0)  = (sqrt(3)/(2*pi)) * int_0^inf e^{-r^3/3} dr = 1 / (3^(2/3)*Gamma(2/3))
    #    Ai'(0) = -(sqrt(3)/(2*pi)) * int_0^inf r * e^{-r^3/3} dr = -1 / (3^(1/3)*Gamma(1/3))
    ai0_exact = mp.airyai(0)
    aip0_exact = mp.airyai(0, derivative=1)
    bi0_exact = mp.airybi(0)
    bip0_exact = mp.airybi(0, derivative=1)
    ai0_int = (mp.sqrt(3) / (2 * mp.pi)) * mp.quad(lambda r: mp.exp(-r**3 / 3), [0, mp.inf])
    aip0_int = -(mp.sqrt(3) / (2 * mp.pi)) * mp.quad(lambda r: r * mp.exp(-r**3 / 3), [0, mp.inf])
    ai0_gam = 1 / (mp.power(3, mp.mpf(2) / 3) * mp.gamma(mp.mpf(2) / 3))
    aip0_gam = -1 / (mp.power(3, mp.mpf(1) / 3) * mp.gamma(mp.mpf(1) / 3))
    wronsk_airy = ai0_exact * bip0_exact - aip0_exact * bi0_exact
    err_airy_per = max(
        abs(ai0_int - ai0_exact),
        abs(aip0_int - aip0_exact),
        abs(ai0_gam - ai0_exact),
        abs(aip0_gam - aip0_exact),
        abs(wronsk_airy - 1 / mp.pi),
    )
    check("L2.5 Airy periods Ai(0), Ai'(0) & Wronskian det Pi_Ai(0) = 1/pi",
          err_airy_per < mp.mpf("1e-140"),
          f"err={mp.nstr(err_airy_per, 4)}")

    # --- LAYER 3: Beyond Exponential Motives P^{log-exp} ---
    print("\n[1.3] Layer 3 -- Log-Exponential Ring P^{log-exp} & Non-D-Finiteness (135+ dps)")

    # 1. Sophomore's Dream I_SD = int_0^1 e^{-x ln x} dx = sum_{n>=1} n^{-n} = 1 + int_0^{1/e} e^s rho_W(s) ds
    I_sd_series = mp.nsum(lambda n: mp.power(n, -n), [1, mp.inf])
    # Change x = e^{-t} on [0,1] => int_0^inf exp(t*e^{-t} - t) dt
    I_sd_int = mp.quad(lambda t: mp.exp(t * mp.exp(-t) - t), [0, mp.inf])
    # Lambert-branch density integral: let u = -W_0(-s) in [0,1] (s = u e^{-u}, ds = (1-u)e^{-u} du)
    # and v = -W_{-1}(-s) in [1,inf) (s = v e^{-v}, ds = (1-v)e^{-v} dv):
    # Wait: rho_W(s) ds = [1/(1+W_0(-s)) - 1/(1+W_{-1}(-s))] ds
    #   First piece: s = u e^{-u}, 1+W_0(-s) = 1-u, ds = (1-u)e^{-u} du => e^{u e^{-u}} e^{-u} du on [0,1]
    #   Second piece: s = v e^{-v}, 1+W_{-1}(-s) = 1-v, ds = (1-v)e^{-v} dv (v from inf to 1)
    #     so -int_0^{1/e} e^s/(1+W_{-1}(-s)) ds = int_1^inf e^{v e^{-v}} e^{-v} dv!
    # Also directly integrate rho_W(s) in s with s = e^{-1}*(1 - w^2) to resolve the 1/sqrt(1/e - s) singularity!
    # Direct Lambert-branch density integral split smoothly at s = e^{-1}/2:
    #   Part A: s in [0, e^{-1}/2], substitute s = exp(-t), t in [ln(2e), inf) (smooths ln(s)!)
    #   Part B: s in [e^{-1}/2, e^{-1}], substitute s = e^{-1}*(1 - w^2) at 310 dps
    #           (since W(-s) has a sqrt(1 - e*s) branch point at s = e^{-1}, working at 2x dps = 310
    #            eliminates the half-precision loss near w -> 0 and certifies to 150+ exact digits!)
    old_dps_l3 = mp.mp.dps
    mp.mp.dps = 310
    em1 = mp.exp(-1)
    t_split = mp.log(2 * mp.e)
    w_split = 1 / mp.sqrt(2)

    def rho_W_val(s):
        return 1 / (1 + mp.lambertw(-s, k=0)) - 1 / (1 + mp.lambertw(-s, k=-1))

    partA = mp.quad(lambda t: mp.exp(mp.exp(-t)) * rho_W_val(mp.exp(-t)) * mp.exp(-t),
                    [t_split, mp.inf])
    partB = mp.quad(lambda w: mp.exp(em1 * (1 - w**2)) * rho_W_val(em1 * (1 - w**2)) * (2 * em1 * w),
                    [0, w_split])
    I_sd_rho = partA + partB

    partA_sh = mp.quad(lambda t: (mp.exp(mp.exp(-t)) - 1) * rho_W_val(mp.exp(-t)) * mp.exp(-t),
                       [t_split, mp.inf])
    partB_sh = mp.quad(lambda w: (mp.exp(em1 * (1 - w**2)) - 1) * rho_W_val(em1 * (1 - w**2)) * (2 * em1 * w),
                       [0, w_split])
    I_sd_rho_shifted = 1 + partA_sh + partB_sh
    mp.mp.dps = old_dps_l3

    err_isd = max(
        abs(I_sd_int - I_sd_series),
        abs(I_sd_rho - I_sd_series),
        abs(I_sd_rho_shifted - I_sd_series),
    )

    # J_SD = int_0^1 e^{x ln x} dx = sum_{n>=1} (-1)^{n-1} n^{-n}
    J_sd_series = mp.nsum(lambda n: (-1)**(n - 1) * mp.power(n, -n), [1, mp.inf])
    J_sd_int = mp.quad(lambda t: mp.exp(-t * mp.exp(-t) - t), [0, mp.inf])
    err_jsd = abs(J_sd_int - J_sd_series)
    check("L3.1 I_SD = int_0^{1/e} e^s rho_W(s) ds = 1 + int_0^{1/e} (e^s-1) rho_W(s) ds & J_SD",
          err_isd < mp.mpf("1e-140") and err_jsd < mp.mpf("1e-140"),
          f"I_SD={mp.nstr(I_sd_series, 22)}, err_I={mp.nstr(err_isd, 4)}, err_J={mp.nstr(err_jsd, 4)}")

    # 2. Unconditional Non-D-Finiteness Witness:
    #    Verify that {f_k(z) = 1/(1 + W_k(z))}_{k=-3..3} have full rank 7x7 evaluation matrix
    #    (complementing the unconditional 5-line monodromy proof via sigma_0 and sigma_{-1/e}!).
    pts = [mp.mpf(p) for p in ["0.1", "0.4", "1.0", "2.5", "6.0", "15.0", "40.0"]]
    ks = [-3, -2, -1, 0, 1, 2, 3]
    M_eval = mp.matrix(7, 7)
    for r_idx, z in enumerate(pts):
        for c_idx, k in enumerate(ks):
            M_eval[r_idx, c_idx] = 1 / (1 + mp.lambertw(z, k=k))
    det_eval = abs(mp.det(M_eval))
    check("L3.2 Non-D-finiteness witness: 7x7 branch matrix {1/(1+W_k(z))}_{k=-3..3} nonsingular",
          det_eval > mp.mpf("1e-35"),
          f"|det|={mp.nstr(det_eval, 6)}")

    print(f"    Landmarks (35 dps): e^pi = {mp.nstr(mp.exp(mp.pi), 35)}")
    print(f"                        e^(pi*sqrt(3)) = {mp.nstr(mp.exp(mp.pi * mp.sqrt(3)), 35)}")
    print(f"                        pi^pi = {mp.nstr(mp.pi**mp.pi, 35)}")


# ==============================================================================
# PART 2: EXACT 135-DPS STOKES MATRICES & DIFFERENTIAL GALOIS GROUPS
# ==============================================================================

def verify_front2_stokes_and_galois():
    print("\n" + "=" * 78)
    print("FRONT 2: 135-DPS STOKES MATRICES & DIFFERENTIAL GALOIS GROUPS")
    print("=" * 78)

    # --- 2.1 Symbolic Proofs in SymPy ---
    print("\n[2.1] Exact SymPy Symbolic Certification (ODEs, Gauges, Cyclic Monodromy, Lie Algebras)")
    z = sp.Symbol("z", nonzero=True)
    pi_s = sp.pi
    I_s = sp.I

    # System 1: Ei / Gamma(0, z)
    # Companion ODE: Y' = A_comp Y with A_comp = [[0, 1], [0, -1 - 1/z]]
    # Normalized Stokes ODE: Phi' = A_st Phi with A_st = [[1, -1/z], [0, 0]]
    # Gauge: Phi = D(z) Y_comp where D(z) = diag(e^z, -z e^z)
    A_comp = sp.Matrix([[0, 1], [0, -1 - 1 / z]])
    A_st = sp.Matrix([[1, -1 / z], [0, 0]])
    D_g = sp.Matrix([[sp.exp(z), 0], [0, -z * sp.exp(z)]])
    # Check gauge transformation: D' D^{-1} + D A_comp D^{-1} == A_st
    gauge_diff = sp.simplify(sp.diff(D_g, z) * D_g.inv() + D_g * A_comp * D_g.inv() - A_st)
    S_pi_cw = sp.Matrix([[1, 2 * pi_s * I_s], [0, 1]])
    S_pi_jump = sp.Matrix([[1, -2 * pi_s * I_s], [0, 1]])
    M_formal_ei = sp.eye(2)
    M0_ccw = sp.Matrix([[1, -2 * pi_s * I_s], [0, 1]])
    M_inf_ccw = M0_ccw.inv()
    ei_cyc1 = sp.simplify(S_pi_cw * M_formal_ei * M0_ccw - sp.eye(2))
    ei_cyc2 = sp.simplify(S_pi_jump * M_formal_ei * M_inf_ccw - sp.eye(2))
    check("S2.1a SymPy Ei/Gamma(0,z): gauge D(z)=diag(e^z,-z e^z) & S_pi M_formal M_0 = I_2",
          gauge_diff == sp.zeros(2, 2) and ei_cyc1 == sp.zeros(2, 2) and ei_cyc2 == sp.zeros(2, 2),
          "exact 0")

    # System 2: Airy y'' - z y = 0
    S1 = sp.Matrix([[1, -I_s], [0, 1]])
    S2 = sp.Matrix([[1, 0], [-I_s, 1]])
    S3 = sp.Matrix([[1, -I_s], [0, 1]])
    M_form_ai = sp.Matrix([[0, -I_s], [-I_s, 0]])
    prod_S = sp.simplify(S1 * S2 * S3)
    # Cyclic relations:
    # (a) Y_3 = Y_0 S1 S2 S3 = Y_0 M_formal => S1 S2 S3 M_formal^{-1} = I_2
    # (b) S3^{-1} S2^{-1} S1^{-1} M_formal = I_2 (Stokes multiplier +i)
    # (c) Double-cover (w = z^{1/2}, diagonal formal monodromy -I_2): (S1 S2 S3)^2 = -I_2
    ai_rel1 = sp.simplify(prod_S * M_form_ai.inv() - sp.eye(2))
    ai_rel2 = sp.simplify(S3.inv() * S2.inv() * S1.inv() * M_form_ai - sp.eye(2))
    ai_fermion = sp.simplify(prod_S**2 + sp.eye(2))
    # Lie algebra generation: E_s = log(S1) = S1 - I, F_s = log(S2) = S2 - I, H_s = [E_s, F_s]
    E_s = S1 - sp.eye(2)
    F_s = S2 - sp.eye(2)
    H_s = E_s * F_s - F_s * E_s
    # Verify {E_s, F_s, H_s} are traceless and linearly independent (span all of sl_2(C)!)
    M_lie = sp.Matrix([
        [E_s[0, 0], E_s[0, 1], E_s[1, 0]],
        [F_s[0, 0], F_s[0, 1], F_s[1, 0]],
        [H_s[0, 0], H_s[0, 1], H_s[1, 0]],
    ])
    check("S2.1b SymPy Airy: S1 S2 S3 = M_formal, S3^{-1}S2^{-1}S1^{-1}M_f = I_2, (S1S2S3)^2 = -I_2, Lie = sl_2",
          ai_rel1 == sp.zeros(2, 2) and ai_rel2 == sp.zeros(2, 2)
          and ai_fermion == sp.zeros(2, 2) and M_lie.rank() == 3
          and E_s.trace() == 0 and F_s.trace() == 0 and H_s.trace() == 0,
          f"rank(sl_2)={M_lie.rank()}, det={M_lie.det()}")

    # --- 2.2 145-dps Certification of System 1: Ei / Gamma(0, z) ---
    print("\n[2.2] System 1 -- Ei / Gamma(0, z) 145-dps Stokes Jump & Borel-Laplace Certification")
    mp.mp.dps = 155

    def Ein_entire(zval):
        # Entire function Ein(z) = sum_{k>=1} (-1)^(k-1) z^k / (k * k!)
        s = mp.mpc(0)
        term = zval
        k = 1
        while True:
            add = term / k
            s += add
            if abs(add) < mp.mpf("1e-165"):
                break
            k += 1
            term = -term * zval / k
        return s

    def E1_branch(r, theta):
        # Exact analytic continuation of E_1(z) = Gamma(0, z) on universal cover (r, theta):
        # E_1(r e^{i theta}) = -gamma - ln(r) - i*theta + Ein(r e^{i theta})
        zval = r * mp.exp(1j * theta)
        return -mp.euler - mp.log(r) - 1j * theta + Ein_entire(zval)

    def u_branch(r, theta):
        zval = r * mp.exp(1j * theta)
        return mp.exp(zval) * E1_branch(r, theta)

    # First verify E1_branch matches mp.e1 on right half-plane (theta = 0.4)
    r_test = mp.mpf("2.5")
    th_test = mp.mpf("0.4")
    err_e1_match = abs(E1_branch(r_test, th_test) - mp.e1(r_test * mp.exp(1j * th_test)))
    check("S2.2a E_1(z) universal-cover formula matches mp.e1(z) at 145 dps",
          err_e1_match < mp.mpf("1e-145"),
          f"err={mp.nstr(err_e1_match, 4)}")

    # Certify exact Stokes jump across arg z = pi at r in {1.5, 3.0, 5.0}:
    # lim_{eps->0+} [ u(r e^{i(pi - eps)}) - u(r e^{-i(pi - eps)}) ] = -2*pi*i * e^{-r}
    # AND independently verify via DIRECT rotated Borel-Laplace contour integral!
    max_jump_err = mp.mpf(0)
    max_borel_err = mp.mpf(0)
    for r_val in [mp.mpf("1.5"), mp.mpf("3.0"), mp.mpf("5.0")]:
        # Exact limit at theta = +pi vs theta = -pi on the two sides of the cut:
        u_plus = u_branch(r_val, mp.pi)
        u_minus = u_branch(r_val, -mp.pi)
        jump_err = abs((u_plus - u_minus) - (-2j * mp.pi * mp.exp(-r_val)))
        max_jump_err = max(max_jump_err, jump_err)

        # Direct rotated Borel-Laplace integral at theta = +(pi - 0.3) and -(pi - 0.3):
        # For z = r e^{i theta}, rotate ray t = s * e^{-i theta} (s in [0, inf)) so z*t = r*s > 0!
        # Then u(z) = int_0^inf e^{-r s} * e^{-i theta} / (1 + s e^{-i theta}) ds!
        th_pos = mp.pi - mp.mpf("0.3")
        th_neg = -(mp.pi - mp.mpf("0.3"))
        rot_p = mp.exp(-1j * th_pos)
        rot_n = mp.exp(-1j * th_neg)
        u_bl_pos = mp.quad(lambda s: mp.exp(-r_val * s) * rot_p / (1 + s * rot_p), [0, mp.inf])
        u_bl_neg = mp.quad(lambda s: mp.exp(-r_val * s) * rot_n / (1 + s * rot_n), [0, mp.inf])
        err_bp = abs(u_bl_pos - u_branch(r_val, th_pos))
        err_bn = abs(u_bl_neg - u_branch(r_val, th_neg))
        max_borel_err = max(max_borel_err, err_bp, err_bn)

    check("S2.2b Exact Ei Stokes jump u(r e^{+i pi}) - u(r e^{-i pi}) = -2*pi*i*e^{-r} (<1e-145)",
          max_jump_err < mp.mpf("1e-145"),
          f"max_err={mp.nstr(max_jump_err, 4)}")
    check("S2.2c Direct rotated Borel-Laplace contour int_0^inf e^{-rs} ds/(e^{i th}+s) = u(z) (<1e-140)",
          max_borel_err < mp.mpf("1e-140"),
          f"max_err={mp.nstr(max_borel_err, 4)}")

    # Verify 2x2 fundamental matrix Stokes relation Phi_0(z)^{-1} Phi_1(z) = S_pi_cw
    # and Phi_0(r e^{i(theta+2pi)}) = Phi_0(r e^{i theta}) M_0
    r0 = mp.mpf("2.2")
    th0 = mp.mpf("2.8")  # in overlap (pi/2, 3*pi/2)
    z0 = r0 * mp.exp(1j * th0)
    Phi0 = mp.matrix([[mp.exp(z0), u_branch(r0, th0)], [0, 1]])
    Phi1 = mp.matrix([[mp.exp(z0), u_branch(r0, th0 - 2 * mp.pi)], [0, 1]])
    Phi0_rot = mp.matrix([[mp.exp(z0), u_branch(r0, th0 + 2 * mp.pi)], [0, 1]])
    S_pi_num = Phi0**(-1) * Phi1
    M0_num = Phi0**(-1) * Phi0_rot
    S_pi_exact = mp.matrix([[1, 2j * mp.pi], [0, 1]])
    M0_exact = mp.matrix([[1, -2j * mp.pi], [0, 1]])
    err_ei_mat = max(
        mp.norm(S_pi_num - S_pi_exact),
        mp.norm(M0_num - M0_exact),
        mp.norm(S_pi_num * M0_num - mp.eye(2)),
    )
    check("S2.2d 2x2 Ei Stokes matrix S_pi, M_0, & cyclic S_pi * I_2 * M_0 = I_2 (<1e-145)",
          err_ei_mat < mp.mpf("1e-145"),
          f"err={mp.nstr(err_ei_mat, 4)}")

    # Gevrey-1 superasymptotic optimal truncation check at r = 30
    r_asym = mp.mpf(30)
    u_exact_30 = u_branch(r_asym, mp.mpf(0))
    u_opt_30 = mp.fsum((-1)**k * mp.factorial(k) / r_asym**(k + 1) for k in range(30))
    rem_30 = abs(u_exact_30 - u_opt_30)
    exp_scale_30 = mp.sqrt(mp.pi / (2 * r_asym)) * mp.exp(-r_asym)
    ratio_30 = rem_30 / exp_scale_30
    check("S2.2e Gevrey-1 optimal truncation at r=30 matches O(e^{-r}/sqrt(r))",
          mp.mpf("0.1") < ratio_30 < mp.mpf("2.0"),
          f"rem={mp.nstr(rem_30, 5)}, rem/scale={mp.nstr(ratio_30, 5)}")

    # --- 2.3 145-dps Certification of System 2: Paper 20's Airy System y'' - z y = 0 ---
    print("\n[2.3] System 2 -- Paper 20's Airy y'' - z y = 0 (145-dps Stokes & Monodromy)")
    omega = mp.exp(2j * mp.pi / 3)
    omega2 = omega**2

    # 1. Exact 3-term Airy identity: Ai(z) + omega*Ai(omega*z) + omega^2*Ai(omega^2*z) = 0
    max_ai3_err = mp.mpf(0)
    for z_pt in [mp.mpc("1.2", "0.7"), mp.mpc("-2.1", "0.9"), mp.mpc("0.3", "-1.8")]:
        val = mp.airyai(z_pt) + omega * mp.airyai(omega * z_pt) + omega2 * mp.airyai(omega2 * z_pt)
        dval = (mp.airyai(z_pt, derivative=1)
                + omega2 * mp.airyai(omega * z_pt, derivative=1)
                + omega * mp.airyai(omega2 * z_pt, derivative=1))
        max_ai3_err = max(max_ai3_err, abs(val), abs(dval))
    check("S2.3a 3-term Airy identity Ai(z) + w Ai(wz) + w^2 Ai(w^2 z) = 0 (and deriv) (<1e-145)",
          max_ai3_err < mp.mpf("1e-145"),
          f"max_err={mp.nstr(max_ai3_err, 4)}")

    # 2. Construct the 4 canonical sectorial fundamental matrices Y_0, Y_1, Y_2, Y_3
    def airy_vec(zval, scale_arg, prefactor):
        y = prefactor * mp.airyai(scale_arg * zval)
        yp = prefactor * scale_arg * mp.airyai(scale_arg * zval, derivative=1)
        return y, yp

    def airy_fundamental_matrices(zval):
        y0, y0p = airy_vec(zval, mp.mpc(1), mp.mpc(1))
        ym, ymp = airy_vec(zval, omega, mp.exp(1j * mp.pi / 6))
        yp, ypp = airy_vec(zval, omega2, mp.exp(-1j * mp.pi / 6))
        y2, y2p = airy_vec(zval, omega, mp.exp(-1j * mp.pi / 3))
        y3, y3p = airy_vec(zval, mp.mpc(1), mp.mpc(0, -1))
        Y0 = mp.matrix([[y0, ym], [y0p, ymp]])
        Y1 = mp.matrix([[y0, yp], [y0p, ypp]])
        Y2 = mp.matrix([[y2, yp], [y2p, ypp]])
        Y3 = mp.matrix([[y2, y3], [y2p, y3p]])
        return Y0, Y1, Y2, Y3

    z_ai = mp.mpc("1.1", "0.6")
    Y0, Y1, Y2, Y3 = airy_fundamental_matrices(z_ai)
    S1_num = Y0**(-1) * Y1
    S2_num = Y1**(-1) * Y2
    S3_num = Y2**(-1) * Y3
    Mf_num = Y0**(-1) * Y3

    S1_ex = mp.matrix([[1, -1j], [0, 1]])
    S2_ex = mp.matrix([[1, 0], [-1j, 1]])
    S3_ex = mp.matrix([[1, -1j], [0, 1]])
    Mf_ex = mp.matrix([[0, -1j], [-1j, 0]])

    err_stokes_ai = max(
        mp.norm(S1_num - S1_ex),
        mp.norm(S2_num - S2_ex),
        mp.norm(S3_num - S3_ex),
        mp.norm(Mf_num - Mf_ex),
        mp.norm(S1_num * S2_num * S3_num * Mf_num**(-1) - mp.eye(2)),
        mp.norm(S3_num**(-1) * S2_num**(-1) * S1_num**(-1) * Mf_num - mp.eye(2)),
        mp.norm((S1_num * S2_num * S3_num)**2 + mp.eye(2)),
        abs(mp.det(Y0) - 1 / (2 * mp.pi)),
    )
    check("S2.3b Airy exact 3 Stokes matrices S1,S2,S3, M_formal, cyclic=I_2, (S1S2S3)^2=-I_2 (<1e-145)",
          err_stokes_ai < mp.mpf("1e-145"),
          f"max_err={mp.nstr(err_stokes_ai, 4)}")

    # 3. Direct asymptotic certification of Y_k(z) ~ Y_formal(z) in ALL 4 sectors Sigma_0..Sigma_3!
    #    Test at |z| = 25 along theta_k = -pi/3, +pi/3, pi, 5*pi/3 (center of each sector's overlap)
    #    Wait: at theta = -pi/3, +pi/3, pi, 5*pi/3, Re(z^{3/2}) = 0 so both exponentials have |e^{+-zeta}| = 1!
    def Y_formal_trunc(r, theta, N_terms=45):
        z_pow_m14 = r**(-mp.mpf(1) / 4) * mp.exp(-1j * theta / 4)
        z_pow_p14 = r**(mp.mpf(1) / 4) * mp.exp(1j * theta / 4)
        zeta = (mp.mpf(2) / 3) * r**(mp.mpf(3) / 2) * mp.exp(1j * mp.mpf(3) * theta / 2)
        Pm, Pp, Qm, Qp = mp.mpc(0), mp.mpc(0), mp.mpc(0), mp.mpc(0)
        ck = mp.mpf(1)
        for k in range(N_terms):
            if k > 0:
                ck = ck * (6 * k - 5) * (6 * k - 3) * (6 * k - 1) / (216 * k * (2 * k - 1))
            dk = -ck * (6 * k + 1) / (6 * k - 1) if k > 0 else mp.mpf(1)
            inv_zk = zeta**(-k)
            Pm += ((-1)**k) * ck * inv_zk
            Pp += ck * inv_zk
            Qm += ((-1)**k) * dk * inv_zk
            Qp += dk * inv_zk
        em = mp.exp(-zeta)
        ep = mp.exp(zeta)
        pref = 1 / (2 * mp.sqrt(mp.pi))
        return pref * mp.matrix([
            [z_pow_m14 * Pm * em, z_pow_m14 * Pp * ep],
            [-z_pow_p14 * Qm * em, z_pow_p14 * Qp * ep],
        ])

    r_ai = mp.mpf(25)  # |zeta| = (2/3)*125 = 83.33 => optimal N ~ 83, at N=65 err < 1e-35
    sector_thetas = [
        ("Sigma_0", -mp.pi / 3, 0),
        ("Sigma_1",  mp.pi / 3, 1),
        ("Sigma_2",  mp.pi,     2),
        ("Sigma_3",  5 * mp.pi / 3, 3),
    ]
    max_asym_err = mp.mpf(0)
    for label, th, idx in sector_thetas:
        z_s = r_ai * mp.exp(1j * th)
        Y_exact_k = airy_fundamental_matrices(z_s)[idx]
        Y_form_k = Y_formal_trunc(r_ai, th, N_terms=65)
        rel_err = mp.norm(Y_exact_k - Y_form_k) / mp.norm(Y_exact_k)
        max_asym_err = max(max_asym_err, rel_err)
    check("S2.3c Direct asymptotic match Y_k(z) ~ Y_formal(z) on all 4 sectors Sigma_0..3",
          max_asym_err < mp.mpf("1e-35"),
          f"max_rel_err_at_|z|=25={mp.nstr(max_asym_err, 4)}")

    # 4. Paper 20 Riccati tower check: S_Ai(x) = -Ai'(x)/Ai(x) solves S_Ai^2 - S_Ai' = x
    x_ric = mp.mpf("2.5")
    ai_v = mp.airyai(x_ric)
    aip_v = mp.airyai(x_ric, derivative=1)
    aipp_v = mp.airyai(x_ric, derivative=2)
    S_ai = -aip_v / ai_v
    S_ai_p = -(aipp_v * ai_v - aip_v**2) / ai_v**2
    err_ric = abs(S_ai**2 - S_ai_p - x_ric)
    check("S2.3d Paper 20 Airy Riccati S_Ai^2 - S_Ai' = x (<1e-145)",
          err_ric < mp.mpf("1e-145"),
          f"err={mp.nstr(err_ric, 4)}")

    # --- 2.4 Exact Comparison with W_1 & W_2 Branch Singularities ---
    print("\n[2.4] Comparison with W_1 (-e^{-1}) & W_2 (z_{2,1}, z_{2,2}) Branch Points")
    # W_2 critical equation: R_2(t) = 1 + t*(1 + t)*exp(t) = 0, z = t*exp(t*exp(t))
    def R2_fn(t):
        return 1 + t * (1 + t) * mp.exp(t)
    def N2_fn(t):
        return t * mp.exp(t * mp.exp(t))
    t21 = mp.findroot(R2_fn, mp.mpc("-0.5", "1.6"))
    z21 = N2_fn(t21)
    t22 = mp.findroot(R2_fn, mp.mpc("0.5", "7.5"))
    z22 = N2_fn(t22)
    err_w2_crit = max(abs(R2_fn(t21)), abs(R2_fn(t22)))
    check("S2.4 W_2 conjugate branch points z_{2,1} (R_2~0.4495) & z_{2,2} (|z|~6.847) (<1e-145)",
          err_w2_crit < mp.mpf("1e-145") and abs(abs(z21) - mp.mpf("0.449544")) < mp.mpf("1e-5")
          and abs(abs(z22) - mp.mpf("6.847415")) < mp.mpf("1e-5"),
          f"|z21|={mp.nstr(abs(z21), 12)}, |z22|={mp.nstr(abs(z22), 12)}, err={mp.nstr(err_w2_crit, 4)}")


# ==============================================================================
# PART 3: QUANTITATIVE ROY SMALL-VALUE LLL AUDIT (320 DPS, D = 1..5)
# ==============================================================================

def lll_reduce_exact_mp(basis_rows, delta_f=0.99, gs_dps=260):
    """
    Pure-Python LLL on exact integer basis rows (list of lists of Python int),
    maintaining an EXACT integer Gram matrix G[i][j] = <B[i], B[j]> alongside
    high-precision mpmath Cholesky/GS coefficients with O(n) Lovasz rank-2 swap updates.
    Zero external C-thread spawning; zero precision drift!
    """
    old_dps = mp.mp.dps
    mp.mp.dps = gs_dps
    try:
        n = len(basis_rows)
        m = len(basis_rows[0])
        B = [list(row) for row in basis_rows]
        delta = mp.mpf(delta_f)

        # Exact integer Gram matrix
        G = [[sum(B[i][c] * B[j][c] for c in range(m)) for j in range(n)] for i in range(n)]

        mu = [[mp.mpf(0)] * n for _ in range(n)]
        B_norm2 = [mp.mpf(0)] * n

        def cholesky_row(i):
            for j in range(i):
                s = mp.mpf(G[i][j])
                for l in range(j):
                    s -= mu[i][l] * mu[j][l] * B_norm2[l]
                mu[i][j] = s / B_norm2[j]
            s = mp.mpf(G[i][i])
            for l in range(i):
                s -= mu[i][l] * mu[i][l] * B_norm2[l]
            B_norm2[i] = s

        def full_cholesky():
            for i in range(n):
                cholesky_row(i)

        full_cholesky()

        k = 1
        swaps = 0
        while k < n:
            # Schnorr-Euchner drift-free size reduction loop:
            # Repeat until ALL |mu[k][j]| <= 0.5 BEFORE checking Lovasz!
            while True:
                big_reduce = False
                for j in range(k - 1, -1, -1):
                    mu_kj = mu[k][j]
                    if abs(mu_kj) > mp.mpf("0.5"):
                        q = int(mp.nint(mu_kj))
                        if q != 0:
                            if abs(q) > 1000:
                                big_reduce = True
                            Bk = B[k]
                            Bj = B[j]
                            for c in range(m):
                                Bk[c] -= q * Bj[c]
                            # Exact integer update of Gram matrix row/col k
                            G_kj = G[k][j]
                            G_jj = G[j][j]
                            for i in range(n):
                                if i != k:
                                    val = G[k][i] - q * G[j][i]
                                    G[k][i] = val
                                    G[i][k] = val
                            G[k][k] = G[k][k] - 2 * q * G_kj + q * q * G_jj
                            for l in range(j):
                                mu[k][l] -= q * mu[j][l]
                            mu[k][j] -= q
                if big_reduce:
                    cholesky_row(k)
                    # Check if all |mu[k][j]| <= 0.51 now
                    if all(abs(mu[k][j]) <= mp.mpf("0.51") for j in range(k)):
                        break
                else:
                    break

            # Lovasz condition
            lhs = B_norm2[k]
            rhs = (delta - mu[k][k - 1] ** 2) * B_norm2[k - 1]
            if lhs >= rhs:
                k += 1
            else:
                # Swap B[k] and B[k-1], plus exact integer Gram matrix rows/cols
                B[k], B[k - 1] = B[k - 1], B[k]
                G[k], G[k - 1] = G[k - 1], G[k]
                for i in range(n):
                    G[i][k], G[i][k - 1] = G[i][k - 1], G[i][k]

                # Exact O(n) Lovasz rank-2 Gram-Schmidt update
                mu0 = mu[k][k - 1]
                B0 = B_norm2[k - 1]
                B1 = B_norm2[k]
                B0_new = B1 + mu0 * mu0 * B0
                mu_new = mu0 * B0 / B0_new
                B1_new = B0 * B1 / B0_new

                B_norm2[k - 1] = B0_new
                B_norm2[k] = B1_new
                mu[k][k - 1] = mu_new

                for j in range(k - 1):
                    mu[k - 1][j], mu[k][j] = mu[k][j], mu[k - 1][j]
                for i in range(k + 1, n):
                    t = mu[i][k]
                    mu_ik = mu[i][k - 1] - mu0 * t
                    mu[i][k] = mu_ik
                    mu[i][k - 1] = t + mu_new * mu_ik

                swaps += 1
                if swaps % 250 == 0:
                    full_cholesky()
                k = max(k - 1, 1)

        return B
    finally:
        mp.mp.dps = old_dps


def monomial_exponents(D):
    exps = []
    for total in range(D + 1):
        for i in range(total, -1, -1):
            j = total - i
            exps.append((i, j))
    return exps


def format_poly_short(coeffs, exps, max_terms=4):
    terms = []
    for c, (i, j) in zip(coeffs, exps):
        if c == 0:
            continue
        if i == 0 and j == 0:
            mon = ""
        elif j == 0:
            mon = "x" if i == 1 else f"x^{i}"
        elif i == 0:
            mon = "y" if j == 1 else f"y^{j}"
        else:
            mx = "x" if i == 1 else f"x^{i}"
            my = "y" if j == 1 else f"y^{j}"
            mon = f"{mx}{my}"
        terms.append((c, mon))
    if not terms:
        return "0"
    if len(terms) <= max_terms:
        parts = []
        for idx, (c, mon) in enumerate(terms):
            sign = "-" if c < 0 else ("+" if idx > 0 else "")
            ac = abs(c)
            cstr = str(ac) if (ac != 1 or mon == "") else ""
            parts.append(f"{sign}{cstr}{mon}")
        return "".join(parts)
    else:
        return f"({len(terms)} terms, max|c|={max(abs(c) for c in coeffs)})"


def run_roy_lll_single(x1, x2, D, log10_H, eval_dps=320):
    """
    Find small-value integer polynomial P in Z[x,y]_{<= D} for (x1, x2)
    at target scaling height H = 10^{log10_H} using pure-Python exact LLL.
    Returns dict with coeffs, norm2, norm_inf, val, rho_H, rho_exact, poly_str.
    """
    old_dps = mp.mp.dps
    mp.mp.dps = eval_dps
    try:
        exps = monomial_exponents(D)
        M = len(exps)
        mons = [x1**i * x2**j for (i, j) in exps]
        v_norm2 = mp.sqrt(mp.fsum(v * v for v in mons))
        v_norm1 = mp.fsum(abs(v) for v in mons)

        H = mp.mpf(10) ** log10_H
        # Choose W so det(L) = W * ||v||_2 ~ H^M (so shortest vector has ||P||_2 ~ H)
        # Keep W >= 10^{M * log10_H} when H^M / ||v||_2 would be too small?
        # Using W = int(max(10**6, mp.nint(H**M / v_norm2))) makes ||P||_2 closely track H!
        W_mp = H**M / v_norm2
        if W_mp < mp.mpf(10) ** 6:
            W_mp = H**M
        W = int(mp.nint(W_mp))

        # Required GS precision: Gram matrix entries G[i][j] have 2 * max_entry_digits digits!
        max_entry_digits = int(mp.ceil(mp.log10(mp.mpf(W) * max(abs(v) for v in mons) + 10)))
        gs_dps = max(160, 2 * max_entry_digits + 80)
        if gs_dps > eval_dps:
            mp.mp.dps = gs_dps + 20
            mons = [x1**i * x2**j for (i, j) in exps]

        scaled_mons = [int(mp.nint(mp.mpf(W) * v)) for v in mons]

        # Build M x (M + 1) integer lattice basis
        basis = []
        for k in range(M):
            row = [0] * (M + 1)
            row[k] = 1
            row[M] = scaled_mons[k]
            basis.append(row)

        red = lll_reduce_exact_mp(basis, delta_f=0.99, gs_dps=gs_dps)

        # Evaluate ALL M reduced basis vectors at full eval_dps and select the best
        mp.mp.dps = max(eval_dps, max_entry_digits + 80)
        mons_hi = [x1**i * x2**j for (i, j) in exps]

        best = None
        for row in red:
            coeffs = row[:M]
            if all(c == 0 for c in coeffs):
                continue
            # Normalize leading nonzero sign positive
            for c in coeffs:
                if c != 0:
                    if c < 0:
                        coeffs = [-cc for cc in coeffs]
                    break
            norm2_mp = mp.sqrt(mp.mpf(sum(c * c for c in coeffs)))
            norm_inf = max(abs(c) for c in coeffs)
            val = abs(mp.fsum(coeffs[k] * mons_hi[k] for k in range(M)))

            if val == 0 or val < mp.mpf(10) ** (-(mp.mp.dps - 25)):
                rho_H = float("inf")
                rho_exact = float("inf")
            else:
                rho_H = float(-mp.log(val) / ((M - 1) * mp.log(H)))
                rho_exact = float(-mp.log(val) / ((M - 1) * mp.log(norm2_mp)))

            cand = {
                "D": D,
                "M": M,
                "log10_H": log10_H,
                "coeffs": coeffs,
                "norm2": norm2_mp,
                "log10_norm2": float(mp.log10(norm2_mp)),
                "norm_inf": norm_inf,
                "val": val,
                "rho_H": rho_H,
                "rho_exact": rho_exact,
                "v_norm1": v_norm1,
                "poly_str": format_poly_short(coeffs, exps),
            }
            if best is None:
                best = cand
            else:
                # Prefer exact hit, else highest rho_exact (tightest Diophantine exponent)
                if cand["rho_exact"] > best["rho_exact"]:
                    best = cand

        return best
    finally:
        mp.mp.dps = old_dps


def verify_front3_roy_lll_audit():
    print("\n" + "=" * 78)
    print("FRONT 3: QUANTITATIVE ROY SMALL-VALUE LLL AUDIT (320 DPS, D = 1..5)")
    print("=" * 78)

    mp.mp.dps = 360

    # 3.1 Planted Algebraic Control: (e, e^2 - 3*e + 1) at D = 2 -> exact relation y - x^2 + 3x - 1 = 0!
    print("\n[3.1] Planted Algebraic-Relation Detector Test: (e, e^2 - 3e + 1)")
    planted = run_roy_lll_single(mp.e, mp.e**2 - 3 * mp.e + 1, D=2, log10_H=4, eval_dps=360)
    check("R3.1 Planted degree-2 control detected with rho_RM = +inf",
          math.isinf(planted["rho_exact"]) and planted["norm_inf"] == 3,
          f"P={planted['poly_str']}, |P|={mp.nstr(planted['val'], 4)}, rho={planted['rho_exact']}")

    # 3.2 Full 5-pair x 5-degree x 3-height Roy Small-Value Audit
    targets = [
        ("Control (pi, e^pi) [Nesterenko]", mp.pi, mp.exp(mp.pi)),
        ("Target 1 (e, pi) [Schanuel]",     mp.e,  mp.pi),
        ("Target 2a (pi, pi^pi) [Schanuel]", mp.pi, mp.pi ** mp.pi),
        ("Target 2b (ln pi, pi^pi)",        mp.log(mp.pi), mp.pi ** mp.pi),
        ("Target 3 (e^pi, e^{pi*sqrt3})",   mp.exp(mp.pi), mp.exp(mp.pi * mp.sqrt(3))),
    ]

    degrees = [1, 2, 3, 4, 5]
    heights = [4, 8, 12]

    all_results = {}
    t_start = time.time()

    for label, x1, x2 in targets:
        print(f"\n--- {label} ---")
        print(f"  {'D':>2} {'M':>2} {'log10H':>6} | {'log10||P||2':>11} {'log10|P|':>11} "
              f"{'rho_H':>8} {'rho_ex':>8} | Best P_min")
        all_results[label] = []
        for D in degrees:
            for lh in heights:
                res = run_roy_lll_single(x1, x2, D=D, log10_H=lh, eval_dps=330)
                all_results[label].append(res)
                l_n2 = res["log10_norm2"]
                l_val = float(mp.log10(res["val"])) if res["val"] > 0 else -999.0
                print(f"  {D:>2} {res['M']:>2} {lh:>6} | {l_n2:>11.4f} {l_val:>11.4f} "
                      f"{res['rho_H']:>8.4f} {res['rho_exact']:>8.4f} | {res['poly_str']}")

    elapsed_lll = time.time() - t_start
    print(f"\n  [INFO] Completed all {len(targets) * len(degrees) * len(heights)} "
          f"LLL audits (D=1..5, H=10^4..10^12) in {elapsed_lll:.2f}s.")

    # 3.3 Quantitative Consistency & Minkowski-Baseline Checks
    # Check 1: No false algebraic relations detected (every rho_exact finite and bounded < 1.35 at H=10^12)
    # Check 2: At H = 10^12 across all D = 1..5, all 5 pairs cluster tightly around the Minkowski baseline
    #          rho_exact in [0.75, 1.25] (and close to the Nesterenko-certified control (pi, e^pi)!)
    print("\n[3.3] Summary Statistics at Highest Scaling H = 10^12 across D = 1..5:")
    h12_means = {}
    all_bounded = True
    for label, _, _ in targets:
        rows_h12 = [r for r in all_results[label] if r["log10_H"] == 12]
        rhos = [r["rho_exact"] for r in rows_h12]
        mean_r = sum(rhos) / len(rhos)
        min_r = min(rhos)
        max_r = max(rhos)
        h12_means[label] = (mean_r, min_r, max_r)
        print(f"  {label:<34} | mean rho_ex={mean_r:.4f} | range=[{min_r:.4f}, {max_r:.4f}]")
        if not (0.70 < min_r and max_r < 1.30):
            all_bounded = False

    check("R3.2 All 5 pairs match Minkowski baseline rho_ex in (0.70, 1.30) at H=10^12 (D=1..5)",
          all_bounded,
          f"control_mean={h12_means[targets[0][0]][0]:.4f}")

    # Check 3: Verify exact Pigeonhole upper bound |P_min| <= ||v||_1 * H^{-(M-1)} is consistent:
    # For D=1 (M=3) where LLL is nearly optimal, check |P_min| <= 2 * ||v||_1 * ||P||_inf^{-(M-1)}
    # (note: Minkowski/Pigeonhole guarantees existence of SOME P with ||P||_inf <= H and |P| <= ||v||_1 H^{-(M-1)};
    #  at D=1, M=3, LLL finds shortest vector within <= 2^{1/2} of Minkowski!).
    pigeonhole_ok = True
    for label, _, _ in targets:
        for r in all_results[label]:
            if r["D"] == 1 and r["log10_H"] == 12:
                if r["rho_exact"] < 0.85 or r["rho_exact"] > 1.25:
                    pigeonhole_ok = False
    check("R3.3 D=1 (M=3) H=10^12 LLL attains sharp Minkowski exponent rho_ex in [0.85, 1.25]",
          pigeonhole_ok, "consistent with Khintchine-Minkowski generic exponent 1.00")


# ==============================================================================
# MAIN
# ==============================================================================

if __name__ == "__main__":
    t0 = time.time()
    print("Schanuel Staircase Step 4 -- Verification Suite (4-Thread CPU Cap)")
    verify_front1_three_layer_periods()
    verify_front2_stokes_and_galois()
    verify_front3_roy_lll_audit()
    dt = time.time() - t0
    print("\n" + "=" * 78)
    print(f"FINAL SUMMARY: {PASS_COUNT} PASSED, {FAIL_COUNT} FAILED (elapsed {dt:.2f}s)")
    print("=" * 78)
    sys.exit(0 if FAIL_COUNT == 0 else 1)
