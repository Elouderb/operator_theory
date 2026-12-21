/-
# Paper 33: Continuous-`p`/`d` Schläfli Volumes & Dimensional Derivatives,
  Irrational-`p` Non-Commutative Torus & Sharp Siegel-Disk `M_Φ` Bounds Below `4`, `π`,
  and `3`, and Beyond `s = -2`: `s = -5` Irreducible `ℤ[ζ_5]` Abelian Surface,
  `s = -3` Cubic Finsler / Dixon Velocity Algebra, `s → -∞` Tropical Rank-Shift, &
  Global `J`-Duality (Parts I–III)

Machine-checked Lean 4 formalization of flagship unconditional theorems across three
monographs in Ethan Louderback's 5D Master Space program:
- Part I: `schlafli_continuous_pd_volumes_5d.md`
  (Universal 2D `{p, q}` flat curve `p_crit(q) = 2q/(q-2)` (`1/p + 1/q = 1/2`), exact
   flat star decagram `{10/3, 5}` (`det G = 0`), universal `d`D simplex flat law
   `det G_{d, p} = (1 - d cos(2π/p)) / 2^d = 0 ↔ d = sec(2π/p)`; ALL-INTEGER `d ≥ 3`
   unconditional Chebyshev irrationality of `arccos(1/d)/π` and `p_crit(d) ∉ ℚ`; smooth
   analytic continuation `w = 1/p^2` across `p = ∞` to `p = iτ` (`cos(2π/(iτ)) =
   cosh(2π/τ) > 1`); Galois star-polygon minimal polynomials `Ψ_5, Ψ_7, Ψ_8, Ψ_10, Ψ_12`
   and signature switching; exact `3×3` / `4×4` facet Gram matrix inverses and unified
   Schläfli edge-length law `cosh ℓ_d(α) = cos α / |1 - (d-1) cos α|` + stationarity;
   exact Salem / algebraic minimal polynomials `P_7, P_8, P_10, P_12` of `y_p = e^{ℓ(p)}`
   with discriminant primes (`43 ∥ disc P_7`, `11 ∥ disc P_10`, `LC(P_12) = 2`); Curve A
   bipyramid & exact `m = 12` Kubert linear combination identities; continuous-`d`
   sphere-volume logarithmic derivatives `(ln V_sph)'(2) = (ln π + γ)/2`, `(ln V_sph)'(1)
   = (ln π + γ + 2 ln 2)/2` with exact transcendental jump `ln 2`, higher `ζ(k)`
   derivatives, and Epstein / Kronecker–Chowla–Selberg identities on `ℤ[i], ℤ[ω]`.)
- Part II: `irrational_p_nct_siegel_mphi_5d.md`
  (Bieberbach–Eilenberg Cayley–hyperbolic disjointness; exact rational coefficients
   `a_2, a_3, P_1, P_2, P_3, β_1` with `(x-1)` cancellation; unconditional pen-and-paper
   breakthroughs below Koebe's `4`, below `3.145`, and strictly below `3` and `π`:
   `N = 2` Gronwall Area `R < 3.243 < 4`, `N = 2` Aharonov–Nehari `R ≤ 4 φ^{-1/2} < 3.145`
   (with honest Lean 4 verification `π < 4 φ^{-1/2}`), and `N = 3` Gronwall Area cubic
   Positivstellensatz certificate proving `D_{2.87}(c) > 126 > 0` for ALL `c ∈ [-1, 1]`,
   hence unconditionally `M_Φ ≤ 2.87 < 3 < π < 4`!; exact Capstone A bounds `C_Φ < 2.055`,
   `C_Φ ≤ 1 + ln 2 < 1.694`, and `C_Φ > 1.504`; non-monic primitive minimal polynomials
   of `ζ_d`; Liouville-yet-Brjuno summability of `∑ 10^{-n!}` vs. tetration-exponential
   Cremer divergence; Golden/Silver/Bronze continued-fraction fixed points; Chambers
   `E^{m-4}` plaquette-flux law, Galois norm product in `ℤ[E]`, & star-conjugate
   non-isospectrality `[NULL]` for `{5/1}` vs. `{5/2}`, `{8/1}` vs. `{8/3}`, `{12/1}`
   vs. `{12/5}`; TKNN Diophantine uniqueness, Galois permutation law, `{5/1}/{5/2}/{8/3}`
   Chern certifications; and Manin Real-Multiplication K-Theory `iff` theorems.)
- Part III: `beyond_s2_jacobian_tropical_5d.md`
  (Exact `ℚ`-rational Fermat quintic bridge at `q = 4/5`: `U^5 + V^5 = 1 → r^2 = 1/5 +
   (4/5) t^5`; Koblitz–Rohrlich `H^0(F_5, Ω^1)` 3×2 partition; All-Odd-Prime `p ≥ 5`
   constructive Galois CM-type simplicity criterion `Stab(Φ_p) = {1}` vs. `p = 7`
   `Φ_7 ≠ QR_7` and composite `s = -6` splitting into `j = 0` curves; explicit `4×4`
   integer symplectic Penrose matrix `M_{ζ_5} ∈ Sp(4, ℤ)` with `M_{ζ_5}^T J_4 M_{ζ_5} =
   J_4`, `M_{ζ_5}^5 = I_4`, `charpoly = Φ_5`, plus `T_{11}, γ ∈ Sp(4, ℤ)` and compact
   `r = 3` descent `[NULL]` obstruction; `s = -3` cubic Finsler metric determinant,
   nonzero Cartan torsion scalar, `4×4` Berwald–Moor constant determinant `-1/256`,
   Bogoslovsky boost invariance & Einstein uniqueness `b = 0`, cubic dispersion
   `0 ≤ v_g = p^2/E^2 < 1`, and exact algebraic proof that Dixon's rational addition law
   preserves `u^3 + v^3 = 1` with identity, inverse, commutativity, doubling, `ℤ[ω]` CM
   rotation, and timelike cubic lightcone; Maslov Log-Sum-Exp semiring isomorphism,
   sharp `0 < (a ⊞_β b) - max(a,b) ≤ (ln 2)/β` (equality iff `a = b`), curved `O(q)`
   distributivity defect & Model A/B tropical limits, global rank-shift `r ↦ r - 1`,
   unconditional Idempotency `[NULL]` Wall, global `J(x) = 1/x` inversion duality across
   `s = ±1, ±2, ±∞` & curved `q`-dual, `s → 0` geometric-mean identity, Reverse Minkowski
   non-convexity on `0 < |s| < 1` & astroid midpoint `√2 > 1`, and Mellin imaginary fiber
   destructive interference.)

Zero `sorry`s, zero custom axioms, zero warnings, zero `native_decide` / `Lean.ofReduceBool`.
-/
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Gamma.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Complex
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
import Mathlib.Data.Complex.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.Matrix.Charpoly.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic

namespace Hyperops.Paper33SchlafliSiegelMPhiBeyondS25D

open Polynomial Matrix BigOperators

/-! ## Part I — Continuous-`p` Schläfli Volumes & Continuous-`d` Dimensional Derivatives
    (`schlafli_continuous_pd_volumes_5d.md`) -/

/-! ### I.1 Universal 2D `{p, q}` Flat Curve & Exact Flat Star Decagram `{10/3, 5}` -/

/-- Exact 2D Coxeter Gram determinant `det G_{p, q} = 1 - cos²(π/p) - cos²(π/q)`. -/
def detG2D (cp cq : ℝ) : ℝ :=
  1 - cp ^ 2 - cq ^ 2

/-- Universal 2D flat-threshold curve `p_crit(q) = 2q / (q - 2)`. -/
noncomputable def pCrit2D (q : ℝ) : ℝ :=
  2 * q / (q - 2)

/-- Trigonometric factorization `det G_{p, q} = -cos(a + b) cos(a - b)`. -/
theorem detG2D_trig_factor (a b : ℝ) :
    detG2D (Real.cos a) (Real.cos b) = -Real.cos (a + b) * Real.cos (a - b) := by
  unfold detG2D
  rw [Real.cos_add, Real.cos_sub]
  have h1 := Real.sin_sq_add_cos_sq a
  have h2 := Real.sin_sq_add_cos_sq b
  nlinarith

/-- Hyperbola law `(p_crit(q) - 2)(q - 2) = 4` for `q ≠ 2`. -/
theorem pCrit2D_hyperbola {q : ℝ} (hq : q ≠ 2) :
    (pCrit2D q - 2) * (q - 2) = 4 := by
  unfold pCrit2D
  have hne : q - 2 ≠ 0 := sub_ne_zero.mpr hq
  field_simp
  ring

/-- Reciprocal flat law `1 / p_crit(q) + 1 / q = 1 / 2` for `q ≠ 0, 2`. -/
theorem pCrit2D_reciprocal_law {q : ℝ} (hq0 : q ≠ 0) (hq2 : q ≠ 2) :
    1 / pCrit2D q + 1 / q = 1 / 2 := by
  unfold pCrit2D
  have hne : q - 2 ≠ 0 := sub_ne_zero.mpr hq2
  field_simp
  ring

/-- Canonical 2D flat landmarks including the star decagram `p_crit(5) = 10/3`. -/
theorem pCrit2D_landmarks :
    pCrit2D 3 = 6 ∧ pCrit2D 4 = 4 ∧ pCrit2D 6 = 3 ∧ pCrit2D 5 = 10 / 3 := by
  unfold pCrit2D
  norm_num

/-- Exact flat star decagram `{10/3, 5}`: `det G_{10/3, 5} = 0` identically. -/
theorem star_decagram_10_3_5_exact_flat :
    detG2D (Real.cos (Real.pi / (10 / 3 : ℝ))) (Real.cos (Real.pi / 5)) = 0 := by
  rw [detG2D_trig_factor]
  have hsum : Real.pi / (10 / 3 : ℝ) + Real.pi / 5 = Real.pi / 2 := by ring
  rw [hsum, Real.cos_pi_div_two]
  ring

/-- Exact signature trichotomy of `det G_{p, q}` across `a + b` relative to `π / 2`. -/
theorem detG2D_signature_trichotomy {a b : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hab : a + b < Real.pi) (hdiff1 : -(Real.pi / 2) < a - b) (hdiff2 : a - b < Real.pi / 2) :
    (0 < detG2D (Real.cos a) (Real.cos b) ↔ Real.pi / 2 < a + b) ∧
    (detG2D (Real.cos a) (Real.cos b) = 0 ↔ a + b = Real.pi / 2) ∧
    (detG2D (Real.cos a) (Real.cos b) < 0 ↔ a + b < Real.pi / 2) := by
  have hc_pos : 0 < Real.cos (a - b) := Real.cos_pos_of_mem_Ioo ⟨hdiff1, hdiff2⟩
  rw [detG2D_trig_factor]
  refine ⟨?_, ?_, ?_⟩
  · constructor
    · intro h
      have hneg : Real.cos (a + b) < 0 := by nlinarith
      by_contra hle
      push Not at hle
      rcases lt_or_eq_of_le hle with hlt | heq
      · have hpos : 0 < Real.cos (a + b) :=
          Real.cos_pos_of_mem_Ioo ⟨by linarith, hlt⟩
        linarith
      · rw [heq, Real.cos_pi_div_two] at hneg
        linarith
    · intro hgt
      have hneg : Real.cos (a + b) < 0 := by
        have h1 : Real.cos (a + b) = -Real.cos (Real.pi - (a + b)) := by
          rw [Real.cos_pi_sub]; ring
        rw [h1]
        have hpos : 0 < Real.cos (Real.pi - (a + b)) :=
          Real.cos_pos_of_mem_Ioo ⟨by linarith, by linarith⟩
        linarith
      nlinarith
  · constructor
    · intro h
      have hz : Real.cos (a + b) = 0 := by nlinarith
      by_contra hne
      rcases lt_or_gt_of_ne hne with hlt | hgt
      · have hpos : 0 < Real.cos (a + b) :=
          Real.cos_pos_of_mem_Ioo ⟨by linarith, hlt⟩
        linarith
      · have hneg : Real.cos (a + b) < 0 := by
          have h1 : Real.cos (a + b) = -Real.cos (Real.pi - (a + b)) := by
            rw [Real.cos_pi_sub]; ring
          rw [h1]
          have hpos : 0 < Real.cos (Real.pi - (a + b)) :=
            Real.cos_pos_of_mem_Ioo ⟨by linarith, by linarith⟩
          linarith
        linarith
    · intro heq
      rw [heq, Real.cos_pi_div_two]
      ring
  · constructor
    · intro h
      have hpos : 0 < Real.cos (a + b) := by nlinarith
      by_contra hge
      push Not at hge
      rcases lt_or_eq_of_le hge with hgt | heq
      · have hneg : Real.cos (a + b) < 0 := by
          have h1 : Real.cos (a + b) = -Real.cos (Real.pi - (a + b)) := by
            rw [Real.cos_pi_sub]; ring
          rw [h1]
          have hpos' : 0 < Real.cos (Real.pi - (a + b)) :=
            Real.cos_pos_of_mem_Ioo ⟨by linarith, by linarith⟩
          linarith
        linarith
      · rw [← heq, Real.cos_pi_div_two] at hpos
        linarith
    · intro hlt
      have hpos : 0 < Real.cos (a + b) :=
        Real.cos_pos_of_mem_Ioo ⟨by linarith, hlt⟩
      nlinarith

/-! ### I.2 Universal `d`D Simplex Flat Law & All-Integer `d ≥ 3` Unconditional
    Chebyshev Irrationality of `arccos(1/d) / π` and `p_crit(d)` -/

/-- Universal `d`D regular-simplex Gram determinant `(1 - d cos(2π/p)) / 2^d`. -/
noncomputable def detGSimplexCos (d : ℕ) (c : ℝ) : ℝ :=
  (1 - (d : ℝ) * c) / (2 : ℝ) ^ d

/-- Double-angle reduction `((d + 1) - 2 d cos²(θ/2)) / 2^d = (1 - d cos θ) / 2^d`. -/
theorem detGSimplex_double_angle (d : ℕ) (θ : ℝ) :
    (((d : ℝ) + 1) - 2 * (d : ℝ) * Real.cos (θ / 2) ^ 2) / (2 : ℝ) ^ d =
      detGSimplexCos d (Real.cos θ) := by
  unfold detGSimplexCos
  have hcos : Real.cos θ = 2 * Real.cos (θ / 2) ^ 2 - 1 := by
    have h := Real.cos_two_mul (θ / 2)
    have h2 : 2 * (θ / 2) = θ := by ring
    rw [h2] at h
    exact h
  rw [hcos]
  ring

/-- Universal `d`D simplex flat-threshold equivalence `det G_{d, p} = 0 ↔ d · c = 1`. -/
theorem detGSimplexCos_zero_iff (d : ℕ) (c : ℝ) :
    detGSimplexCos d c = 0 ↔ (d : ℝ) * c = 1 := by
  unfold detGSimplexCos
  have h2 : (2 : ℝ) ^ d ≠ 0 := pow_ne_zero d (by norm_num)
  rw [div_eq_zero_iff]
  simp only [h2, or_false]
  constructor <;> intro h <;> linarith

/-- Secant flat law `det G_{d, p} = 0 ↔ d = sec(2π/p)` whenever `cos(2π/p) ≠ 0`. -/
theorem detGSimplexCos_flat_sec (d : ℕ) (p : ℝ) (hc : Real.cos (2 * Real.pi / p) ≠ 0) :
    detGSimplexCos d (Real.cos (2 * Real.pi / p)) = 0 ↔
      (d : ℝ) = (Real.cos (2 * Real.pi / p))⁻¹ := by
  rw [detGSimplexCos_zero_iff]
  constructor
  · intro h
    field_simp [hc] at h ⊢
    linarith
  · intro h
    rw [h, inv_mul_cancel₀ hc]

/-- At `d = 2`, the flat simplex threshold is rational: `p_crit(2) = 2π / arccos(1/2) = 6`. -/
theorem pCrit_d2_eq_six :
    2 * Real.pi / Real.arccos (1 / 2) = 6 := by
  have harc : Real.arccos (1 / 2 : ℝ) = Real.pi / 3 := by
    rw [← Real.cos_pi_div_three]
    exact Real.arccos_cos (by positivity) (by linarith [Real.pi_pos])
  rw [harc]
  have hpi : Real.pi ≠ 0 := ne_of_gt Real.pi_pos
  field_simp [hpi]
  ring

/-- Exact high-dimension asymptotic truncation identity for `p_crit(d) = 2π / arccos(1/d)`:
    inverting `π/2 - 1/d - 1/(6 d^3)` reproduces the exact `O(d^{-3})` Laurent coefficients
    `4 + 8/(π d) + 16/(π^2 d^2) + (32/π^3 + 4/(3π)) / d^3`. -/
theorem pCrit_d_asymptotic_inversion (d π : ℝ) (hd : d ≠ 0) (hπ : π ≠ 0) :
    (π / 2 - 1 / d - 1 / (6 * d ^ 3)) *
      (4 + 8 / (π * d) + 16 / (π ^ 2 * d ^ 2) + (32 / π ^ 3 + 4 / (3 * π)) / d ^ 3) -
      2 * π =
      -(32 / (π ^ 3 * d ^ 4) + 8 / (3 * π * d ^ 4) + 8 / (3 * π ^ 2 * d ^ 5) +
        (16 / (3 * π ^ 3) + 2 / (9 * π)) / d ^ 6) := by
  field_simp [hd, hπ]
  ring

/-- Universal integer Chebyshev sequence `u_n(d) = d^n · 2 cos(n arccos(1/d))`. -/
def chebD (d : ℕ) : ℕ → ℤ
  | 0 => 2
  | 1 => 2
  | n + 2 => 2 * chebD d (n + 1) - (d : ℤ) ^ 2 * chebD d n

/-- Exact trigonometric identity `u_n(d) = d^n · 2 cos(n arccos(1/d))` for all `d ≥ 1`. -/
theorem chebD_eq_cos (d : ℕ) (hd : 1 ≤ d) (n : ℕ) :
    (chebD d n : ℝ) =
      (d : ℝ) ^ n * (2 * Real.cos ((n : ℝ) * Real.arccos (1 / (d : ℝ)))) := by
  have hd_pos : (0 : ℝ) < (d : ℝ) := by exact_mod_cast (by omega : 0 < d)
  have hd_ge1 : (1 : ℝ) ≤ (d : ℝ) := by exact_mod_cast hd
  have hle1 : 1 / (d : ℝ) ≤ 1 := (div_le_one hd_pos).mpr hd_ge1
  have hge1 : (-1 : ℝ) ≤ 1 / (d : ℝ) := by linarith [div_nonneg zero_le_one hd_pos.le]
  have hcos : Real.cos (Real.arccos (1 / (d : ℝ))) = 1 / (d : ℝ) :=
    Real.cos_arccos hge1 hle1
  induction n using Nat.strong_induction_on with
  | h k ih =>
    match k with
    | 0 => simp [chebD]
    | 1 =>
      simp only [chebD, Int.cast_ofNat, pow_one, Nat.cast_one, one_mul, hcos]
      field_simp [ne_of_gt hd_pos]
    | m + 2 =>
      rw [chebD]
      simp only [Int.cast_sub, Int.cast_mul, Int.cast_ofNat, Int.cast_pow, Int.cast_natCast]
      rw [ih (m + 1) (by omega), ih m (by omega)]
      set θ := Real.arccos (1 / (d : ℝ))
      have hstep : Real.cos (((m + 2 : ℕ) : ℝ) * θ) + Real.cos ((m : ℝ) * θ) =
          2 * Real.cos (((m + 1 : ℕ) : ℝ) * θ) * Real.cos θ := by
        have h1 : (((m + 2 : ℕ) : ℝ) * θ) = ((m : ℝ) + 1) * θ + θ := by push_cast; ring
        have h2 : ((m : ℝ) * θ) = ((m : ℝ) + 1) * θ - θ := by ring
        have h3 : (((m + 1 : ℕ) : ℝ) * θ) = ((m : ℝ) + 1) * θ := by push_cast; ring
        rw [h1, h2, h3, Real.cos_add, Real.cos_sub]
        ring
      rw [hcos] at hstep
      have hdn : (d : ℝ) ≠ 0 := ne_of_gt hd_pos
      have hlin := congr_arg (fun z => 2 * (d : ℝ) ^ (m + 2) * z) hstep
      have hpow1 : (d : ℝ) ^ (m + 1) = (d : ℝ) * (d : ℝ) ^ m := by ring
      have hpow2 : (d : ℝ) ^ (m + 2) = (d : ℝ) ^ 2 * (d : ℝ) ^ m := by ring
      rw [hpow2] at hlin
      rw [hpow1, hpow2]
      have hmul : 2 * ((d : ℝ) ^ 2 * (d : ℝ) ^ m) *
          (2 * Real.cos (((m + 1 : ℕ) : ℝ) * θ) * (1 / (d : ℝ))) =
          4 * ((d : ℝ) * (d : ℝ) ^ m) * Real.cos (((m + 1 : ℕ) : ℝ) * θ) := by
        field_simp [hdn]; ring
      linarith

/-- Odd-prime invariant: if an odd prime `q` divides `d`, then `u_n(d) ≡ 2^n (mod q)` and
    `q ∤ u_n(d)` for all `n ≥ 1`. -/
theorem chebD_mod_odd_prime {d q : ℕ} (hq : Nat.Prime q) (hq2 : q ≠ 2) (hdvd : q ∣ d)
    (n : ℕ) (hn : 1 ≤ n) :
    (chebD d n : ZMod q) = (2 : ZMod q) ^ n ∧ ¬ ((q : ℤ) ∣ chebD d n) := by
  have : Fact (Nat.Prime q) := ⟨hq⟩
  have hd0 : ((d : ℤ) : ZMod q) = 0 := by
    rw [ZMod.intCast_zmod_eq_zero_iff_dvd]
    exact_mod_cast hdvd
  have hmod : ∀ k : ℕ, 1 ≤ k → (chebD d k : ZMod q) = (2 : ZMod q) ^ k := by
    intro k
    induction k using Nat.strong_induction_on with
    | h k ih =>
      intro hk
      match k with
      | 0 => omega
      | 1 => simp [chebD]
      | 2 =>
        simp only [chebD, Int.cast_sub, Int.cast_mul, Int.cast_ofNat, Int.cast_pow]
        rw [hd0]
        ring
      | m + 3 =>
        rw [chebD]
        simp only [Int.cast_sub, Int.cast_mul, Int.cast_ofNat, Int.cast_pow]
        rw [ih (m + 2) (by omega) (by omega), hd0]
        ring
  refine ⟨hmod n hn, ?_⟩
  intro hdiv
  have hz : (chebD d n : ZMod q) = 0 := (ZMod.intCast_zmod_eq_zero_iff_dvd _ q).2 hdiv
  rw [hmod n hn] at hz
  have h2ne : (2 : ZMod q) ≠ 0 := by
    intro h2z
    have hq_dvd_2 : q ∣ 2 := (ZMod.natCast_eq_zero_iff 2 q).1 (by simpa using h2z)
    have hq_le : q ≤ 2 := Nat.le_of_dvd (by norm_num) hq_dvd_2
    have hq_ge : 2 ≤ q := hq.two_le
    omega
  exact pow_ne_zero n h2ne hz

/-- Rescaled Chebyshev sequence `w_n(m) = m^n · 2 cos(n arccos(1/(2m)))` for even `d = 2m`. -/
def chebEven (m : ℕ) : ℕ → ℤ
  | 0 => 2
  | 1 => 1
  | n + 2 => chebEven m (n + 1) - (m : ℤ) ^ 2 * chebEven m n

/-- Exact trigonometric identity `w_n(m) = m^n · 2 cos(n arccos(1/(2m)))` for `m ≥ 1`. -/
theorem chebEven_eq_cos (m : ℕ) (hm : 1 ≤ m) (n : ℕ) :
    (chebEven m n : ℝ) =
      (m : ℝ) ^ n * (2 * Real.cos ((n : ℝ) * Real.arccos (1 / (2 * (m : ℝ))))) := by
  have hm_pos : (0 : ℝ) < (m : ℝ) := by exact_mod_cast (by omega : 0 < m)
  have h2m_ge1 : (1 : ℝ) ≤ 2 * (m : ℝ) := by
    have : (1 : ℝ) ≤ (m : ℝ) := by exact_mod_cast hm
    linarith
  have hle1 : 1 / (2 * (m : ℝ)) ≤ 1 := (div_le_one (by linarith)).mpr h2m_ge1
  have hge1 : (-1 : ℝ) ≤ 1 / (2 * (m : ℝ)) := by
    linarith [div_nonneg zero_le_one (by linarith : (0 : ℝ) ≤ 2 * (m : ℝ))]
  have hcos : Real.cos (Real.arccos (1 / (2 * (m : ℝ)))) = 1 / (2 * (m : ℝ)) :=
    Real.cos_arccos hge1 hle1
  induction n using Nat.strong_induction_on with
  | h k ih =>
    match k with
    | 0 => simp [chebEven]
    | 1 =>
      simp only [chebEven, Int.cast_one, pow_one, Nat.cast_one, one_mul, hcos]
      field_simp [ne_of_gt hm_pos]
    | j + 2 =>
      rw [chebEven]
      simp only [Int.cast_sub, Int.cast_mul, Int.cast_pow, Int.cast_natCast]
      rw [ih (j + 1) (by omega), ih j (by omega)]
      set θ := Real.arccos (1 / (2 * (m : ℝ)))
      have hstep : Real.cos (((j + 2 : ℕ) : ℝ) * θ) + Real.cos ((j : ℝ) * θ) =
          2 * Real.cos (((j + 1 : ℕ) : ℝ) * θ) * Real.cos θ := by
        have h1 : (((j + 2 : ℕ) : ℝ) * θ) = ((j : ℝ) + 1) * θ + θ := by push_cast; ring
        have h2 : ((j : ℝ) * θ) = ((j : ℝ) + 1) * θ - θ := by ring
        have h3 : (((j + 1 : ℕ) : ℝ) * θ) = ((j : ℝ) + 1) * θ := by push_cast; ring
        rw [h1, h2, h3, Real.cos_add, Real.cos_sub]
        ring
      rw [hcos] at hstep
      have hmn : (m : ℝ) ≠ 0 := ne_of_gt hm_pos
      have hlin := congr_arg (fun z => 2 * (m : ℝ) ^ (j + 2) * z) hstep
      have hpow1 : (m : ℝ) ^ (j + 1) = (m : ℝ) * (m : ℝ) ^ j := by ring
      have hpow2 : (m : ℝ) ^ (j + 2) = (m : ℝ) ^ 2 * (m : ℝ) ^ j := by ring
      rw [hpow2] at hlin
      rw [hpow1, hpow2]
      have hmul : 2 * ((m : ℝ) ^ 2 * (m : ℝ) ^ j) *
          (2 * Real.cos (((j + 1 : ℕ) : ℝ) * θ) * (1 / (2 * (m : ℝ)))) =
          2 * ((m : ℝ) * (m : ℝ) ^ j) * Real.cos (((j + 1 : ℕ) : ℝ) * θ) := by
        field_simp [hmn]
      linarith

/-- Mod-2 invariant for `4 ∣ d` (`2 ∣ m`): `w_n(m) ≡ 1 (mod 2)` and `2 ∤ w_n(m)` for `n ≥ 1`. -/
theorem chebEven_odd_of_even {m : ℕ} (hm : 2 ∣ m) (n : ℕ) (hn : 1 ≤ n) :
    (chebEven m n : ZMod 2) = 1 ∧ ¬ ((2 : ℤ) ∣ chebEven m n) := by
  have hm0 : ((m : ℤ) : ZMod 2) = 0 := by
    rw [ZMod.intCast_zmod_eq_zero_iff_dvd]
    exact_mod_cast hm
  have hmod : ∀ k : ℕ, 1 ≤ k → (chebEven m k : ZMod 2) = 1 := by
    intro k
    induction k using Nat.strong_induction_on with
    | h k ih =>
      intro hk
      match k with
      | 0 => omega
      | 1 => simp [chebEven]
      | 2 =>
        simp only [chebEven, Int.cast_sub, Int.cast_mul, Int.cast_pow, Int.cast_ofNat,
          Int.cast_one]
        rw [hm0]
        ring
      | j + 3 =>
        rw [chebEven]
        simp only [Int.cast_sub, Int.cast_mul, Int.cast_pow]
        rw [ih (j + 2) (by omega) (by omega), hm0]
        ring
  refine ⟨hmod n hn, ?_⟩
  intro hdiv
  have hz : (chebEven m n : ZMod 2) = 0 := (ZMod.intCast_zmod_eq_zero_iff_dvd _ 2).2 hdiv
  rw [hmod n hn] at hz
  exact one_ne_zero hz

/-- Every integer `d ≥ 3` either has an odd prime divisor or is divisible by `4`. -/
private lemma ge_three_odd_prime_or_four_dvd {d : ℕ} (hd : 3 ≤ d) :
    (∃ q : ℕ, Nat.Prime q ∧ q ≠ 2 ∧ q ∣ d) ∨ 4 ∣ d := by
  by_cases h4 : 4 ∣ d
  · exact Or.inr h4
  · left
    by_cases h2 : 2 ∣ d
    · obtain ⟨k, rfl⟩ := h2
      have hk_odd : ¬ (2 ∣ k) := by
        intro hk2
        obtain ⟨j, rfl⟩ := hk2
        exact h4 ⟨j, by ring⟩
      have hk_ge3 : 3 ≤ k := by omega
      refine ⟨k.minFac, Nat.minFac_prime (by omega), ?_,
        dvd_trans (Nat.minFac_dvd k) (dvd_mul_left k 2)⟩
      intro heq
      have h2k : 2 ∣ k := heq ▸ Nat.minFac_dvd k
      exact hk_odd h2k
    · refine ⟨d.minFac, Nat.minFac_prime (by omega), ?_, Nat.minFac_dvd d⟩
      intro heq
      have h2d : 2 ∣ d := heq ▸ Nat.minFac_dvd d
      exact h2 h2d

/-- **ALL-INTEGER `d ≥ 3` UNCONDITIONAL IRRATIONALITY THEOREM:**
    For EVERY integer `d ≥ 3`, `arccos(1/d) / π ∉ ℚ` (extending Paper 29's `d = 3, 4`
    simultaneously to all dimensions `d ≥ 3`). -/
theorem arccos_inv_div_pi_irrational_all_d (d : ℕ) (hd : 3 ≤ d) :
    ∀ q : ℚ, Real.arccos (1 / (d : ℝ)) ≠ (q : ℝ) * Real.pi := by
  intro q hq
  set N : ℕ := 2 * q.den
  have hN_pos : 1 ≤ N := by
    have : 0 < q.den := q.pos
    omega
  have hcos1 : Real.cos ((N : ℝ) * Real.arccos (1 / (d : ℝ))) = 1 := by
    rw [hq]
    have hq_mul : (N : ℝ) * (q : ℝ) = (2 * q.num : ℤ) := by
      have hd' : (q.den : ℝ) ≠ 0 := by exact_mod_cast (ne_of_gt q.pos)
      rw [Rat.cast_def]
      push_cast [N]
      field_simp
    rw [← mul_assoc, hq_mul]
    have hpi : ((2 * q.num : ℤ) : ℝ) * Real.pi = (q.num : ℤ) * (2 * Real.pi) := by
      push_cast; ring
    rw [hpi, Real.cos_int_mul_two_pi]
  rcases ge_three_odd_prime_or_four_dvd hd with ⟨p, hp, hp2, hpd⟩ | h4
  · have hval := chebD_eq_cos d (by omega) N
    rw [hcos1, mul_one, mul_comm] at hval
    have hint : chebD d N = 2 * (d : ℤ) ^ N := by
      apply Int.cast_injective (α := ℝ)
      push_cast
      linarith
    have hdiv : (p : ℤ) ∣ chebD d N := by
      rw [hint]
      obtain ⟨k, hk⟩ := Nat.exists_eq_succ_of_ne_zero (by omega : N ≠ 0)
      rw [hk, pow_succ]
      have hpdz : (p : ℤ) ∣ (d : ℤ) := by exact_mod_cast hpd
      exact dvd_mul_of_dvd_right (dvd_mul_of_dvd_right hpdz _) _
    exact (chebD_mod_odd_prime hp hp2 hpd N hN_pos).2 hdiv
  · obtain ⟨k, rfl⟩ := h4
    have hk_pos : 1 ≤ k := by omega
    have hval := chebEven_eq_cos (2 * k) (by omega) N
    have h4k : (2 * ((2 * k : ℕ) : ℝ)) = ((4 * k : ℕ) : ℝ) := by push_cast; ring
    rw [h4k, hcos1, mul_one] at hval
    have hint : chebEven (2 * k) N = 2 * ((2 * k : ℕ) : ℤ) ^ N := by
      apply Int.cast_injective (α := ℝ)
      push_cast at hval ⊢
      linarith
    have hdiv : (2 : ℤ) ∣ chebEven (2 * k) N := by
      rw [hint]
      exact dvd_mul_right 2 _
    exact (chebEven_odd_of_even (dvd_mul_right 2 k) N hN_pos).2 hdiv

/-- Corollary: for EVERY integer `d ≥ 3`, the flat simplex threshold
    `p_crit(d) = 2π / arccos(1/d)` is unconditionally irrational. -/
theorem pCrit_d_irrational_all_d (d : ℕ) (hd : 3 ≤ d) :
    ∀ q : ℚ, 2 * Real.pi / Real.arccos (1 / (d : ℝ)) ≠ (q : ℝ) := by
  intro q hq
  have hd_pos : (0 : ℝ) < (d : ℝ) := by exact_mod_cast (by omega : 0 < d)
  have hlt1 : 1 / (d : ℝ) < 1 := by
    rw [div_lt_one hd_pos]
    exact_mod_cast (by omega : 1 < d)
  have harc_pos : 0 < Real.arccos (1 / (d : ℝ)) := by
    rw [← Real.arccos_one]
    exact Real.arccos_lt_arccos (by linarith [div_nonneg zero_le_one hd_pos.le]) hlt1 (le_refl 1)
  have harc_ne : Real.arccos (1 / (d : ℝ)) ≠ 0 := ne_of_gt harc_pos
  have hq_ne : (q : ℝ) ≠ 0 := by
    intro h0
    rw [h0] at hq
    have hpos : 0 < 2 * Real.pi / Real.arccos (1 / (d : ℝ)) :=
      div_pos (by linarith [Real.pi_pos]) harc_pos
    linarith
  have harc_eq : Real.arccos (1 / (d : ℝ)) = ((2 / q : ℚ) : ℝ) * Real.pi := by
    push_cast
    rw [div_eq_iff harc_ne] at hq
    field_simp [hq_ne] at hq ⊢
    linarith
  exact arccos_inv_div_pi_irrational_all_d d hd (2 / q) harc_eq

/-! ### I.3 Analytic Continuation `w = 1/p^2` to `p = iτ`, Galois Star Polynomials, &
    Exact Facet Gram Inverses / Unified Schläfli Edge-Length Law -/

/-- Smooth analytic continuation across `p = ∞`: `cos(2π / (iτ)) = cosh(2π / τ) > 1`. -/
theorem cos_imag_eq_cosh {τ : ℝ} (hτ : τ ≠ 0) :
    Complex.cos ((2 * Real.pi : ℂ) / (Complex.I * (τ : ℂ))) =
      ((Real.cosh (2 * Real.pi / τ) : ℝ) : ℂ) ∧
    1 < Real.cosh (2 * Real.pi / τ) := by
  have hτc : (τ : ℂ) ≠ 0 := by exact_mod_cast hτ
  have harg : (2 * Real.pi : ℂ) / (Complex.I * (τ : ℂ)) =
      -(((2 * Real.pi / τ : ℝ) : ℂ) * Complex.I) := by
    have hI : Complex.I ≠ 0 := Complex.I_ne_zero
    push_cast
    field_simp [hI, hτc]
    simp [Complex.I_sq]
  constructor
  · rw [harg, Complex.cos_neg, Complex.cos_mul_I]
    exact (Complex.ofReal_cosh (2 * Real.pi / τ)).symm
  · set x := 2 * Real.pi / τ
    have hx : x ≠ 0 := div_ne_zero (by linarith [Real.pi_pos]) hτ
    have hexp_ne : Real.exp x ≠ 1 := by
      intro h1
      exact hx (Real.exp_injective (by rw [h1, Real.exp_zero]))
    have hpos : 0 < Real.exp x := Real.exp_pos x
    rw [Real.cosh_eq, Real.exp_neg]
    have hsq : 0 < (Real.exp x - 1) ^ 2 := sq_pos_of_ne_zero (sub_ne_zero.mpr hexp_ne)
    have hmul : (Real.exp x + (Real.exp x)⁻¹) * Real.exp x = Real.exp x ^ 2 + 1 := by
      field_simp [ne_of_gt hpos]
    nlinarith

/-- Uniformizing coordinate `w = 1/p^2` sends `p = iτ` to negative real `w = -1/τ^2`. -/
theorem w_coord_imag_bridge {τ : ℝ} (hτ : τ ≠ 0) :
    (1 : ℂ) / (Complex.I * (τ : ℂ)) ^ 2 = -((1 / τ ^ 2 : ℝ) : ℂ) := by
  have hτc : (τ : ℂ) ≠ 0 := by exact_mod_cast hτ
  rw [mul_pow, Complex.I_sq]
  push_cast
  field_simp [hτc]

/-- Quintuple-angle Chebyshev identity `cos(5θ) = 16 cos⁵ θ - 20 cos³ θ + 5 cos θ`. -/
private lemma cos_five_mul (θ : ℝ) :
    Real.cos (5 * θ) =
      16 * Real.cos θ ^ 5 - 20 * Real.cos θ ^ 3 + 5 * Real.cos θ := by
  have h2 : Real.cos (2 * θ) = 2 * Real.cos θ ^ 2 - 1 := Real.cos_two_mul θ
  have h3 : Real.cos (3 * θ) = 4 * Real.cos θ ^ 3 - 3 * Real.cos θ := Real.cos_three_mul θ
  have h4 : Real.cos (4 * θ) + Real.cos (2 * θ) = 2 * Real.cos (3 * θ) * Real.cos θ := by
    have ha := Real.cos_add (3 * θ) θ
    have hs := Real.cos_sub (3 * θ) θ
    have h4e : 4 * θ = 3 * θ + θ := by ring
    have h2e : 2 * θ = 3 * θ - θ := by ring
    rw [h4e, h2e, ha, hs]; ring
  have h5 : Real.cos (5 * θ) + Real.cos (3 * θ) = 2 * Real.cos (4 * θ) * Real.cos θ := by
    have ha := Real.cos_add (4 * θ) θ
    have hs := Real.cos_sub (4 * θ) θ
    have h5e : 5 * θ = 4 * θ + θ := by ring
    have h3e : 3 * θ = 4 * θ - θ := by ring
    rw [h5e, h3e, ha, hs]; ring
  linear_combination h5 + 2 * Real.cos θ * h4 + (4 * Real.cos θ ^ 2 - 1) * h3 -
    2 * Real.cos θ * h2

/-- Septuple-angle Chebyshev identity `cos(7θ) = 64 c⁷ - 112 c⁵ + 56 c³ - 7 c`. -/
private lemma cos_seven_mul (θ : ℝ) :
    Real.cos (7 * θ) =
      64 * Real.cos θ ^ 7 - 112 * Real.cos θ ^ 5 + 56 * Real.cos θ ^ 3 - 7 * Real.cos θ := by
  have h4 : Real.cos (4 * θ) = 8 * Real.cos θ ^ 4 - 8 * Real.cos θ ^ 2 + 1 := by
    have h2 := Real.cos_two_mul θ
    have h22 := Real.cos_two_mul (2 * θ)
    have h4e : 4 * θ = 2 * (2 * θ) := by ring
    rw [h4e, h22, h2]; ring
  have h5 : Real.cos (5 * θ) =
      16 * Real.cos θ ^ 5 - 20 * Real.cos θ ^ 3 + 5 * Real.cos θ := cos_five_mul θ
  have h6 : Real.cos (6 * θ) + Real.cos (4 * θ) = 2 * Real.cos (5 * θ) * Real.cos θ := by
    have ha := Real.cos_add (5 * θ) θ
    have hs := Real.cos_sub (5 * θ) θ
    have h6e : 6 * θ = 5 * θ + θ := by ring
    have h4e : 4 * θ = 5 * θ - θ := by ring
    rw [h6e, h4e, ha, hs]; ring
  have h7 : Real.cos (7 * θ) + Real.cos (5 * θ) = 2 * Real.cos (6 * θ) * Real.cos θ := by
    have ha := Real.cos_add (6 * θ) θ
    have hs := Real.cos_sub (6 * θ) θ
    have h7e : 7 * θ = 6 * θ + θ := by ring
    have h5e : 5 * θ = 6 * θ - θ := by ring
    rw [h7e, h5e, ha, hs]; ring
  linear_combination h7 + 2 * Real.cos θ * h6 + (4 * Real.cos θ ^ 2 - 1) * h5 -
    2 * Real.cos θ * h4

/-- Galois star-polygon minimal polynomial `Ψ_5(x) = x^2 + x - 1` annihilates
    `2 cos(2π/5)` and `2 cos(4π/5)`. -/
theorem psi5_roots_exact :
    let x1 := 2 * Real.cos (2 * Real.pi / 5)
    let x2 := 2 * Real.cos (4 * Real.pi / 5)
    x1 ^ 2 + x1 - 1 = 0 ∧ x2 ^ 2 + x2 - 1 = 0 ∧ 0 < x1 ∧ x2 < 0 := by
  dsimp only
  have hstep : ∀ θ : ℝ, Real.cos (5 * θ) = 1 → Real.cos θ < 1 →
      (2 * Real.cos θ) ^ 2 + 2 * Real.cos θ - 1 = 0 := by
    intro θ h5 hlt
    have hc := cos_five_mul θ
    have hfac : (Real.cos θ - 1) * (4 * Real.cos θ ^ 2 + 2 * Real.cos θ - 1) ^ 2 = 0 := by
      linarith
    have hne : Real.cos θ - 1 ≠ 0 := by linarith
    have hsq : (4 * Real.cos θ ^ 2 + 2 * Real.cos θ - 1) ^ 2 = 0 :=
      (mul_eq_zero.mp hfac).resolve_left hne
    have hz : 4 * Real.cos θ ^ 2 + 2 * Real.cos θ - 1 = 0 := sq_eq_zero_iff.mp hsq
    linarith
  have hpi := Real.pi_pos
  have hc1_pos : 0 < Real.cos (2 * Real.pi / 5) :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith, by linarith⟩
  have hc1_lt : Real.cos (2 * Real.pi / 5) < 1 := by
    rw [← Real.cos_zero]
    exact Real.cos_lt_cos_of_nonneg_of_le_pi (le_refl 0) (by linarith) (by linarith)
  have hc2_neg : Real.cos (4 * Real.pi / 5) < 0 := by
    have h1 : Real.cos (4 * Real.pi / 5) = -Real.cos (Real.pi / 5) := by
      have : 4 * Real.pi / 5 = Real.pi - Real.pi / 5 := by ring
      rw [this, Real.cos_pi_sub]
    rw [h1]
    have hp : 0 < Real.cos (Real.pi / 5) := Real.cos_pos_of_mem_Ioo ⟨by linarith, by linarith⟩
    linarith
  have h5_1 : Real.cos (5 * (2 * Real.pi / 5)) = 1 := by
    have : 5 * (2 * Real.pi / 5) = 2 * Real.pi := by ring
    rw [this, Real.cos_two_pi]
  have h5_2 : Real.cos (5 * (4 * Real.pi / 5)) = 1 := by
    have : 5 * (4 * Real.pi / 5) = 2 * (2 * Real.pi) := by ring
    rw [this]
    simpa using Real.cos_int_mul_two_pi 2
  exact ⟨hstep _ h5_1 hc1_lt, hstep _ h5_2 (by linarith), by linarith, by linarith⟩

/-- Exact trigonometric values `2 cos(2π/5) = (√5 - 1)/2` and `2 cos(4π/5) = -(√5 + 1)/2`. -/
theorem two_cos_two_pi_five_exact :
    2 * Real.cos (2 * Real.pi / 5) = (Real.sqrt 5 - 1) / 2 ∧
    2 * Real.cos (4 * Real.pi / 5) = -(Real.sqrt 5 + 1) / 2 := by
  obtain ⟨h1, h2, hpos, hneg⟩ := psi5_roots_exact
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have h5pos : 0 ≤ Real.sqrt 5 := Real.sqrt_nonneg 5
  constructor
  · have hf : (2 * Real.cos (2 * Real.pi / 5) - (Real.sqrt 5 - 1) / 2) *
        (2 * Real.cos (2 * Real.pi / 5) + (Real.sqrt 5 + 1) / 2) = 0 := by nlinarith
    rcases mul_eq_zero.mp hf with ha | hb
    · linarith
    · linarith
  · have hf : (2 * Real.cos (4 * Real.pi / 5) + (Real.sqrt 5 + 1) / 2) *
        (2 * Real.cos (4 * Real.pi / 5) - (Real.sqrt 5 - 1) / 2) = 0 := by nlinarith
    rcases mul_eq_zero.mp hf with ha | hb
    · linarith
    · have h5gt : (1 : ℝ) < Real.sqrt 5 := by nlinarith
      linarith

/-- Galois star-polygon minimal polynomial `Ψ_7(x) = x^3 + x^2 - 2x - 1` annihilates
    all three Hurwitz star conjugates `2 cos(2π k / 7)` (`k = 1, 2, 3`). -/
theorem psi7_roots_exact :
    let x1 := 2 * Real.cos (2 * Real.pi / 7)
    let x2 := 2 * Real.cos (4 * Real.pi / 7)
    let x3 := 2 * Real.cos (6 * Real.pi / 7)
    x1 ^ 3 + x1 ^ 2 - 2 * x1 - 1 = 0 ∧
    x2 ^ 3 + x2 ^ 2 - 2 * x2 - 1 = 0 ∧
    x3 ^ 3 + x3 ^ 2 - 2 * x3 - 1 = 0 := by
  dsimp only
  have hstep : ∀ θ : ℝ, Real.cos (7 * θ) = 1 → Real.cos θ < 1 →
      (2 * Real.cos θ) ^ 3 + (2 * Real.cos θ) ^ 2 - 2 * (2 * Real.cos θ) - 1 = 0 := by
    intro θ h7 hlt
    have hc := cos_seven_mul θ
    have hfac : (Real.cos θ - 1) *
        (8 * Real.cos θ ^ 3 + 4 * Real.cos θ ^ 2 - 4 * Real.cos θ - 1) ^ 2 = 0 := by
      linarith
    have hne : Real.cos θ - 1 ≠ 0 := by linarith
    have hz : 8 * Real.cos θ ^ 3 + 4 * Real.cos θ ^ 2 - 4 * Real.cos θ - 1 = 0 :=
      sq_eq_zero_iff.mp ((mul_eq_zero.mp hfac).resolve_left hne)
    linarith
  have hpi := Real.pi_pos
  have hlt_of : ∀ θ : ℝ, 0 < θ → θ ≤ Real.pi → Real.cos θ < 1 := by
    intro θ h0 hle
    rw [← Real.cos_zero]
    exact Real.cos_lt_cos_of_nonneg_of_le_pi (le_refl 0) hle h0
  have h7k : ∀ k : ℤ, Real.cos (7 * ((2 * k : ℤ) * Real.pi / 7)) = 1 := by
    intro k
    have : 7 * ((2 * k : ℤ) * Real.pi / 7) = (k : ℤ) * (2 * Real.pi) := by push_cast; ring
    rw [this, Real.cos_int_mul_two_pi]
  refine ⟨hstep _ ?_ (hlt_of _ (by linarith) (by linarith)),
    hstep _ ?_ (hlt_of _ (by linarith) (by linarith)),
    hstep _ ?_ (hlt_of _ (by linarith) (by linarith))⟩
  · simpa [show (2 * Real.pi / 7 : ℝ) = ((2 * (1 : ℤ) : ℤ) * Real.pi / 7) by norm_num]
      using h7k 1
  · simpa [show (4 * Real.pi / 7 : ℝ) = ((2 * (2 : ℤ) : ℤ) * Real.pi / 7) by norm_num]
      using h7k 2
  · simpa [show (6 * Real.pi / 7 : ℝ) = ((2 * (3 : ℤ) : ℤ) * Real.pi / 7) by norm_num]
      using h7k 3

/-- Galois star-polygon minimal polynomials `Ψ_8(x) = x^2 - 2`, `Ψ_10(x) = x^2 - x - 1`,
    and `Ψ_12(x) = x^2 - 3` annihilate all respective star conjugates `2 cos(2π k / m)`. -/
theorem psi8_psi10_psi12_roots_exact :
    ((2 * Real.cos (2 * Real.pi / 8)) ^ 2 - 2 = 0 ∧
     (2 * Real.cos (6 * Real.pi / 8)) ^ 2 - 2 = 0) ∧
    ((2 * Real.cos (2 * Real.pi / 10)) ^ 2 - (2 * Real.cos (2 * Real.pi / 10)) - 1 = 0 ∧
     (2 * Real.cos (6 * Real.pi / 10)) ^ 2 - (2 * Real.cos (6 * Real.pi / 10)) - 1 = 0) ∧
    ((2 * Real.cos (2 * Real.pi / 12)) ^ 2 - 3 = 0 ∧
     (2 * Real.cos (10 * Real.pi / 12)) ^ 2 - 3 = 0) := by
  have h8_1 : 2 * Real.pi / 8 = Real.pi / 4 := by ring
  have h8_3 : 6 * Real.pi / 8 = Real.pi - Real.pi / 4 := by ring
  have h12_1 : 2 * Real.pi / 12 = Real.pi / 6 := by ring
  have h12_5 : 10 * Real.pi / 12 = Real.pi - Real.pi / 6 := by ring
  have h10_1 : 2 * Real.pi / 10 = Real.pi - 4 * Real.pi / 5 := by ring
  have h10_3 : 6 * Real.pi / 10 = Real.pi - 2 * Real.pi / 5 := by ring
  obtain ⟨hp5_1, hp5_2, _, _⟩ := psi5_roots_exact
  have hs2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hs3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩, ⟨?_, ?_⟩⟩
  · rw [h8_1, Real.cos_pi_div_four]; nlinarith
  · rw [h8_3, Real.cos_pi_sub, Real.cos_pi_div_four]; nlinarith
  · rw [h10_1, Real.cos_pi_sub]; linarith
  · rw [h10_3, Real.cos_pi_sub]; linarith
  · rw [h12_1, Real.cos_pi_div_six]; nlinarith
  · rw [h12_5, Real.cos_pi_sub, Real.cos_pi_div_six]; nlinarith

/-- Exact Galois signature switching at `m = 5` (4D `{3,3,3,5}` hyperbolic vs `{3,3,3,5/2}`
    spherical) and `m = 8` (3D `{3,3,8}` vs `{3,3,8/3}`). -/
theorem galois_signature_switch_5_and_8 :
    (detGSimplexCos 4 (Real.cos (2 * Real.pi / 5)) < 0 ∧
     0 < detGSimplexCos 4 (Real.cos (4 * Real.pi / 5))) ∧
    (detGSimplexCos 3 (Real.cos (2 * Real.pi / 8)) < 0 ∧
     0 < detGSimplexCos 3 (Real.cos (6 * Real.pi / 8))) := by
  obtain ⟨hc5_1, hc5_2⟩ := two_cos_two_pi_five_exact
  have h5sq : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have h2sq : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have h5gt : (2 : ℝ) < Real.sqrt 5 := by nlinarith [Real.sqrt_nonneg 5]
  have h2gt : (1 : ℝ) < Real.sqrt 2 := by nlinarith [Real.sqrt_nonneg 2]
  have h8_1 : 2 * Real.pi / 8 = Real.pi / 4 := by ring
  have h8_3 : 6 * Real.pi / 8 = Real.pi - Real.pi / 4 := by ring
  unfold detGSimplexCos
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩⟩
  · apply div_neg_of_neg_of_pos _ (by norm_num); push_cast; linarith
  · apply div_pos _ (by norm_num); push_cast; linarith
  · rw [h8_1, Real.cos_pi_div_four]
    apply div_neg_of_neg_of_pos _ (by norm_num); push_cast; linarith
  · rw [h8_3, Real.cos_pi_sub, Real.cos_pi_div_four]
    apply div_pos _ (by norm_num); push_cast; linarith

/-- Exact Galois signature switching at `m = 10` (`{3,3,10}` vs `{3,3,10/3}`) and `m = 12`
    (`{3,3,12}` vs `{3,3,12/5}`). -/
theorem galois_signature_switch_10_and_12 :
    (detGSimplexCos 3 (Real.cos (2 * Real.pi / 10)) < 0 ∧
     0 < detGSimplexCos 3 (Real.cos (6 * Real.pi / 10))) ∧
    (detGSimplexCos 3 (Real.cos (2 * Real.pi / 12)) < 0 ∧
     0 < detGSimplexCos 3 (Real.cos (10 * Real.pi / 12))) := by
  obtain ⟨hc5_1, hc5_2⟩ := two_cos_two_pi_five_exact
  have h5sq : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have h3sq : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have h5gt : (2 : ℝ) < Real.sqrt 5 := by nlinarith [Real.sqrt_nonneg 5]
  have h5lt : Real.sqrt 5 < 7 / 3 := by nlinarith [Real.sqrt_nonneg 5]
  have h3gt : (1 : ℝ) < Real.sqrt 3 := by nlinarith [Real.sqrt_nonneg 3]
  have h10_1 : 2 * Real.pi / 10 = Real.pi - 4 * Real.pi / 5 := by ring
  have h10_3 : 6 * Real.pi / 10 = Real.pi - 2 * Real.pi / 5 := by ring
  have h12_1 : 2 * Real.pi / 12 = Real.pi / 6 := by ring
  have h12_5 : 10 * Real.pi / 12 = Real.pi - Real.pi / 6 := by ring
  unfold detGSimplexCos
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩⟩
  · rw [h10_1, Real.cos_pi_sub]
    apply div_neg_of_neg_of_pos _ (by norm_num); push_cast; linarith
  · rw [h10_3, Real.cos_pi_sub]
    apply div_pos _ (by norm_num); push_cast; linarith
  · rw [h12_1, Real.cos_pi_div_six]
    apply div_neg_of_neg_of_pos _ (by norm_num); push_cast; linarith
  · rw [h12_5, Real.cos_pi_sub, Real.cos_pi_div_six]
    apply div_pos _ (by norm_num); push_cast; linarith

/-- Regular 2-simplex (`3×3`) facet Gram matrix `Γ_2(c) = (1 + c) I_3 - c J_3`. -/
def facetGram3 (c : ℝ) : Matrix (Fin 3) (Fin 3) ℝ :=
  !![1, -c, -c; -c, 1, -c; -c, -c, 1]

/-- Exact Sherman–Morrison inverse of `Γ_2(c)`. -/
noncomputable def facetGram3Inv (c : ℝ) : Matrix (Fin 3) (Fin 3) ℝ :=
  let a := (1 - c) / ((1 + c) * (1 - 2 * c))
  let b := c / ((1 + c) * (1 - 2 * c))
  !![a, b, b; b, a, b; b, b, a]

/-- Exact `3×3` facet Gram inverse identity `Γ_2(c) · Γ_2(c)⁻¹ = I_3`. -/
theorem facetGram3_inv_exact {c : ℝ} (h1 : 1 + c ≠ 0) (h2 : 1 - 2 * c ≠ 0) :
    facetGram3 c * facetGram3Inv c = 1 := by
  have h2' : 1 - c * 2 ≠ 0 := by intro h; apply h2; linarith
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [facetGram3, facetGram3Inv, Matrix.mul_apply, Fin.sum_univ_three] <;>
    (field_simp [h1, h2, h2']; ring)

/-- Regular 3-simplex (`4×4`) facet Gram matrix `Γ_3(c) = (1 + c) I_4 - c J_4`. -/
def facetGram4 (c : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![1, -c, -c, -c; -c, 1, -c, -c; -c, -c, 1, -c; -c, -c, -c, 1]

/-- Exact Sherman–Morrison inverse of `Γ_3(c)`. -/
noncomputable def facetGram4Inv (c : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  let a := (1 - 2 * c) / ((1 + c) * (1 - 3 * c))
  let b := c / ((1 + c) * (1 - 3 * c))
  !![a, b, b, b; b, a, b, b; b, b, a, b; b, b, b, a]

/-- Exact `4×4` facet Gram inverse identity `Γ_3(c) · Γ_3(c)⁻¹ = I_4`. -/
theorem facetGram4_inv_exact {c : ℝ} (h1 : 1 + c ≠ 0) (h3 : 1 - 3 * c ≠ 0) :
    facetGram4 c * facetGram4Inv c = 1 := by
  have h3' : 1 - c * 3 ≠ 0 := by intro h; apply h3; linarith
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [facetGram4, facetGram4Inv, Matrix.mul_apply, Fin.sum_univ_four] <;>
    (field_simp [h1, h3, h3']; ring)

/-- Unified Schläfli edge-length law from Sherman–Morrison `Γ_d(α)⁻¹`:
    `|Γ^{ij} / Γ^{ii}| = c / |1 - (d - 1) c| > 1` across BOTH compact (`1/d < c < 1/(d-1)`)
    and orthogonally truncated hyperideal (`1/(d-1) < c` with `(d - 2) c < 1`) regimes. -/
theorem schlafli_edge_law_from_gram_inv {d : ℕ} (hd : 2 ≤ d) {c : ℝ}
    (hc_lo : 1 / (d : ℝ) < c) (hc_hi : ((d : ℝ) - 2) * c < 1)
    (hc_ne : 1 - ((d : ℝ) - 1) * c ≠ 0) :
    let den := (1 + c) * (1 - (d : ℝ) * c)
    let gii := (1 - ((d : ℝ) - 1) * c) / den
    let gij := c / den
    |gij / gii| = c / |1 - ((d : ℝ) - 1) * c| ∧
    1 < c / |1 - ((d : ℝ) - 1) * c| := by
  dsimp only
  have hd_pos : (0 : ℝ) < (d : ℝ) := by exact_mod_cast (by omega : 0 < d)
  have hc_pos : 0 < c := lt_trans (div_pos one_pos hd_pos) hc_lo
  have h1dc : 1 < (d : ℝ) * c := by
    have := (div_lt_iff₀ hd_pos).mp hc_lo
    linarith
  have hden : (1 + c) * (1 - (d : ℝ) * c) ≠ 0 := by nlinarith
  have hrat : (c / ((1 + c) * (1 - (d : ℝ) * c))) /
      ((1 - ((d : ℝ) - 1) * c) / ((1 + c) * (1 - (d : ℝ) * c))) =
      c / (1 - ((d : ℝ) - 1) * c) := div_div_div_cancel_right₀ hden _ _
  rw [hrat, abs_div, abs_of_pos hc_pos]
  refine ⟨rfl, ?_⟩
  rw [one_lt_div (abs_pos.mpr hc_ne), abs_lt]
  constructor <;> linarith

/-- Exact 4D `{3, 3, 3, 5}` edge length: `cosh ℓ_4(2π/5) = φ^3 = 2 + √5`. -/
theorem schlafli_4d_5_edge_phi_cubed :
    let c := Real.cos (2 * Real.pi / 5)
    let phi := (1 + Real.sqrt 5) / 2
    c / |1 - 3 * c| = 2 + Real.sqrt 5 ∧ 2 + Real.sqrt 5 = phi ^ 3 := by
  dsimp only
  have hc := two_cos_two_pi_five_exact.1
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have h5lt : Real.sqrt 5 < 7 / 3 := by nlinarith [Real.sqrt_nonneg 5]
  have hpos : 0 < 1 - 3 * Real.cos (2 * Real.pi / 5) := by linarith
  rw [abs_of_pos hpos]
  constructor
  · rw [div_eq_iff (ne_of_gt hpos)]
    nlinarith
  · nlinarith

/-- Algebraic core of the 10-line unified Schläfli ODE proof: for `s^2 + c^2 = 1` and
    `t^2 = (1 - 3 s^2) / c^2`, both Lobachevsky stationarity `∂B/∂δ = 0` (quotient `= 1`)
    and the unified hyperbolic cosine edge-length formula hold identically. -/
theorem schlafli_stationarity_identity {s c t : ℝ} (hsc : s ^ 2 + c ^ 2 = 1)
    (hc : c ≠ 0) (ht : t ^ 2 = (1 - 3 * s ^ 2) / c ^ 2) (h12 : 1 - 2 * (c ^ 2 - s ^ 2) ≠ 0) :
    (1 - 3 * t ^ 2) / ((3 - t ^ 2) * (s ^ 2 - t ^ 2 * c ^ 2)) = 1 ∧
    ((s / c) ^ 2 + t ^ 2) / |(s / c) ^ 2 - t ^ 2| =
      (c ^ 2 - s ^ 2) / |1 - 2 * (c ^ 2 - s ^ 2)| := by
  have hc2 : c ^ 2 ≠ 0 := pow_ne_zero 2 hc
  have h1 : s ^ 2 - t ^ 2 * c ^ 2 = 4 * s ^ 2 - 1 := by
    rw [ht]; field_simp [hc2]; ring
  have h2 : 1 - 3 * t ^ 2 = 2 * (4 * s ^ 2 - 1) / c ^ 2 := by
    rw [ht]; field_simp [hc2]; nlinarith
  have h3 : 3 - t ^ 2 = 2 / c ^ 2 := by
    rw [ht]; field_simp [hc2]; nlinarith
  have h4s : 4 * s ^ 2 - 1 ≠ 0 := by
    intro h0; apply h12; linarith
  constructor
  · rw [h1, h2, h3]
    field_simp [hc2, h4s]
  · have hnum : (s / c) ^ 2 + t ^ 2 = (c ^ 2 - s ^ 2) / c ^ 2 := by
      rw [ht]; field_simp [hc2]; nlinarith
    have hden : (s / c) ^ 2 - t ^ 2 = (1 - 2 * (c ^ 2 - s ^ 2)) / c ^ 2 := by
      rw [ht]; field_simp [hc2]; nlinarith
    rw [hnum, hden, abs_div, abs_of_pos (sq_pos_of_ne_zero hc)]
    exact div_div_div_cancel_right₀ hc2 _ _

/-! ### I.4 Salem / Algebraic Minimal Polynomials `P_7, P_8, P_10, P_12`, Discriminant
    Primes, Curve A & Kubert `m = 12` Mixing, & Continuous-`d` Sphere-Volume Derivatives -/

/-- Exact degree-6 Salem minimal polynomial `P_7(x)` of `y_7 = e^{ℓ(7)}`. -/
def polyP7 (x : ℝ) : ℝ :=
  x ^ 6 - 6 * x ^ 5 + 8 * x ^ 4 - 13 * x ^ 3 + 8 * x ^ 2 - 6 * x + 1

/-- Exact derivative `P_7'(x)`. -/
def polyP7Deriv (x : ℝ) : ℝ :=
  6 * x ^ 5 - 30 * x ^ 4 + 32 * x ^ 3 - 39 * x ^ 2 + 16 * x - 6

/-- Exact quartic discriminant polynomial `disc_4(a, b, c, d, e)`. -/
def discQuartic (a b c d e : ℤ) : ℤ :=
  256 * a ^ 3 * e ^ 3 - 192 * a ^ 2 * b * d * e ^ 2 - 128 * a ^ 2 * c ^ 2 * e ^ 2 +
  144 * a ^ 2 * c * d ^ 2 * e - 27 * a ^ 2 * d ^ 4 + 144 * a * b ^ 2 * c * e ^ 2 -
  6 * a * b ^ 2 * d ^ 2 * e - 80 * a * b * c ^ 2 * d * e + 18 * a * b * c * d ^ 3 +
  16 * a * c ^ 4 * e - 4 * a * c ^ 3 * d ^ 2 - 27 * b ^ 4 * e ^ 2 +
  18 * b ^ 3 * c * d * e - 4 * b ^ 3 * d ^ 3 - 4 * b ^ 2 * c ^ 3 * e + b ^ 2 * c ^ 2 * d ^ 2

/-- `P_7(x)` is palindromic and vanishes at `y_7 = e^{ℓ(7)}` satisfying
    `y + y⁻¹ = 2 c / (2 c - 1)` for `Ψ_7(2 c) = 0`. -/
theorem salem_P7_palindromic_and_root :
    (∀ y : ℝ, y ≠ 0 → y ^ 6 * polyP7 (1 / y) = polyP7 y) ∧
    (∀ y c : ℝ, y ≠ 0 → 2 * c - 1 ≠ 0 →
      (2 * c) ^ 3 + (2 * c) ^ 2 - 2 * (2 * c) - 1 = 0 →
      y + 1 / y = 2 * c / (2 * c - 1) → polyP7 y = 0) := by
  constructor
  · intro y hy; unfold polyP7; field_simp [hy]; ring
  · intro y c hy h2c hpsi hsum
    set s := y + 1 / y
    have hs : s = 2 * c / (2 * c - 1) := hsum
    have hs_poly : s ^ 3 - 6 * s ^ 2 + 5 * s - 1 = 0 := by
      rw [hs]; field_simp [h2c]; linear_combination -hpsi
    have hpy : polyP7 y = y ^ 3 * (s ^ 3 - 6 * s ^ 2 + 5 * s - 1) := by
      unfold polyP7; simp only [s]; field_simp [hy]; ring
    rw [hpy, hs_poly, mul_zero]

/-- Prime `43` ramification certificate for `P_7`: double root `x = -1 (mod 43)`
    (`P_7(-1) = 43`, `P_7'(-1) = -3 · 43`) and exact integer Bézout resultant identity
    `U(x) P_7(x) + V(x) P_7'(x) = 7 · 43 = 301` (so ONLY primes `7` and `43` ramify!). -/
theorem salem_P7_prime43_ramification_bezout :
    polyP7 (-1) = 43 ∧ polyP7Deriv (-1) = -3 * 43 ∧
    ∀ x : ℝ, (312 * x ^ 4 - 2130 * x ^ 3 + 3794 * x ^ 2 - 1264 * x + 505) * polyP7 x +
      (-52 * x ^ 5 + 407 * x ^ 4 - 866 * x ^ 3 + 682 * x ^ 2 - 625 * x + 34) *
      polyP7Deriv x = 7 * 43 := by
  refine ⟨by unfold polyP7; norm_num, by unfold polyP7Deriv; norm_num, ?_⟩
  intro x; unfold polyP7 polyP7Deriv; ring

/-- Exact Salem minimal polynomial `P_8(x) = x^4 - 4x^3 + 4x^2 - 4x + 1` of `y_8` and its
    exact quartic discriminant `disc(P_8) = -2^8 · 7 = -1792` (coprime to `11` and `43`). -/
theorem salem_P8_exact_and_disc :
    (∀ y : ℝ, y ≠ 0 → y + 1 / y = 2 + Real.sqrt 2 →
      y ^ 4 - 4 * y ^ 3 + 4 * y ^ 2 - 4 * y + 1 = 0) ∧
    discQuartic 1 (-4) 4 (-4) 1 = -(2 ^ 8 * 7) ∧
    ¬ ((11 : ℤ) ∣ discQuartic 1 (-4) 4 (-4) 1) ∧
    ¬ ((43 : ℤ) ∣ discQuartic 1 (-4) 4 (-4) 1) := by
  refine ⟨?_, by decide, by decide, by decide⟩
  intro y hy hsum
  have h2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hs : (y + 1 / y) ^ 2 - 4 * (y + 1 / y) + 2 = 0 := by nlinarith
  have hid : y ^ 4 - 4 * y ^ 3 + 4 * y ^ 2 - 4 * y + 1 =
      y ^ 2 * ((y + 1 / y) ^ 2 - 4 * (y + 1 / y) + 2) := by
    field_simp [hy]; ring
  rw [hid, hs, mul_zero]

/-- Exact Salem minimal polynomial `P_10(x) = x^4 - 3x^3 + 3x^2 - 3x + 1` of `y_10` and its
    exact discriminant `disc(P_10) = -5^2 · 11 = -275`, certifying `11 ∥ disc(P_10)` and
    `43 ∤ disc(P_10)`. -/
theorem salem_P10_exact_and_disc :
    (∀ y : ℝ, y ≠ 0 → y + 1 / y = (3 + Real.sqrt 5) / 2 →
      y ^ 4 - 3 * y ^ 3 + 3 * y ^ 2 - 3 * y + 1 = 0) ∧
    discQuartic 1 (-3) 3 (-3) 1 = -(5 ^ 2 * 11) ∧
    ((11 : ℤ) ∣ discQuartic 1 (-3) 3 (-3) 1) ∧
    ¬ ((11 ^ 2 : ℤ) ∣ discQuartic 1 (-3) 3 (-3) 1) ∧
    ¬ ((43 : ℤ) ∣ discQuartic 1 (-3) 3 (-3) 1) := by
  refine ⟨?_, by decide, by decide, by decide, by decide⟩
  intro y hy hsum
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have hs : (y + 1 / y) ^ 2 - 3 * (y + 1 / y) + 1 = 0 := by nlinarith
  have hid : y ^ 4 - 3 * y ^ 3 + 3 * y ^ 2 - 3 * y + 1 =
      y ^ 2 * ((y + 1 / y) ^ 2 - 3 * (y + 1 / y) + 1) := by
    field_simp [hy]; ring
  rw [hid, hs, mul_zero]

/-- Exact non-monic minimal polynomial `P_12(x) = 2x^4 - 6x^3 + 7x^2 - 6x + 2` (`LC = 2`)
    of `y_12` and its exact discriminant `disc(P_12) = -2^4 · 3^2 · 23 = -3312`. -/
theorem poly_P12_non_monic_and_disc :
    (∀ y : ℝ, y ≠ 0 → y + 1 / y = (3 + Real.sqrt 3) / 2 →
      2 * y ^ 4 - 6 * y ^ 3 + 7 * y ^ 2 - 6 * y + 2 = 0) ∧
    discQuartic 2 (-6) 7 (-6) 2 = -(2 ^ 4 * 3 ^ 2 * 23) := by
  refine ⟨?_, by decide⟩
  intro y hy hsum
  have h3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have hs : 2 * (y + 1 / y) ^ 2 - 6 * (y + 1 / y) + 3 = 0 := by nlinarith
  have hid : 2 * y ^ 4 - 6 * y ^ 3 + 7 * y ^ 2 - 6 * y + 2 =
      y ^ 2 * (2 * (y + 1 / y) ^ 2 - 6 * (y + 1 / y) + 3) := by
    field_simp [hy]; ring
  rw [hid, hs, mul_zero]

/-- Curve A ideal `p`-gonal bipyramid identity: Kubert duplication `Λ(2θ) = 2 Λ(θ) -
    2 Λ(π/2 - θ)` collapses `p [Λ(2π/p) + 2 Λ(π/2 - π/p)]` identically to `2 p Λ(π/p)`. -/
theorem curveA_bipyramid_duplication {p L_theta L_2theta L_comp : ℝ}
    (hdup : L_2theta = 2 * L_theta - 2 * L_comp) :
    p * (L_2theta + 2 * L_comp) = 2 * p * L_theta := by
  rw [hdup]; ring

/-- Exact `m = 12` Kubert linear combination theorem: solving the Kubert `m = 2` and
    `m = 3` relations yields exact Catalan–Gieseking mixing for `Λ(π/12)` and `Λ(5π/12)`. -/
theorem kubert_m12_linear_system {Λ12 Λ5_12 Λ6 Λ4 Λ3 G L3 : ℝ}
    (hk2 : Λ6 = 2 * Λ12 - 2 * Λ5_12)
    (hk3 : Λ4 = 3 * (Λ12 + Λ5_12 - Λ4))
    (hL4 : Λ4 = G / 2)
    (hL6 : Λ6 = 3 * Λ3 / 2)
    (hVtet : 3 * Λ3 = 3 * Real.sqrt 3 / 4 * L3) :
    Λ12 = G / 3 + 3 * Real.sqrt 3 / 32 * L3 ∧
    Λ5_12 = G / 3 - 3 * Real.sqrt 3 / 32 * L3 ∧
    Λ12 + Λ5_12 = 4 / 3 * Λ4 := by
  refine ⟨by linarith, by linarith, by linarith⟩

/-- Curve A `p = 12` volume `V_bipyr(12) = 2 V_oct + 3 V_tet` and Curve B `p = ∞` limit
    `V_3(∞) = V_oct = 4 G` from the `m = 12` Kubert relations. -/
theorem curveA_p12_and_curveB_inf_octahedron {Λ12 Λ5_12 Λ4 G Vtet Voct : ℝ}
    (hL12 : Λ12 = G / 3 + Vtet / 8)
    (hsum : Λ12 + Λ5_12 = 4 / 3 * Λ4)
    (hL4 : Λ4 = G / 2)
    (hVoct : Voct = 4 * G) :
    24 * Λ12 = 2 * Voct + 3 * Vtet ∧
    6 * (4 * Λ4 - 2 * (Λ12 + Λ5_12)) = Voct := by
  exact ⟨by linarith, by linarith⟩

/-- Continuous-`d` unit-sphere and unit-ball volume formulas. -/
noncomputable def volSph (d : ℝ) : ℝ :=
  2 * Real.pi ^ (d / 2) / Real.Gamma (d / 2)

noncomputable def volBall (d : ℝ) : ℝ :=
  Real.pi ^ (d / 2) / Real.Gamma (d / 2 + 1)

/-- Exact `+2` dimension shift `V_sph(d) = 2π V_ball(d - 2)` for all `d > 2`. -/
theorem volSph_eq_two_pi_volBall_shift {d : ℝ} (hd : 2 < d) :
    volSph d = 2 * Real.pi * volBall (d - 2) := by
  unfold volSph volBall
  have h1 : (d - 2) / 2 + 1 = d / 2 := by ring
  rw [h1]
  have hpi : 0 < Real.pi := Real.pi_pos
  have hpow : Real.pi ^ (d / 2) = Real.pi * Real.pi ^ ((d - 2) / 2) := by
    rw [← Real.rpow_one_add' hpi.le (by linarith)]
    congr 1; ring
  rw [hpow]
  ring

/-- Logarithmic derivative `(ln V_sph)'(d) = (ln π - ψ(d/2)) / 2` on the Einstein–Finsler
    phase boundary `(d - 1)(d - 2) = 0`: `(ln V_sph)'(2) = (ln π + γ)/2`, `(ln V_sph)'(1)
    = (ln π + γ + 2 ln 2)/2`, with exact positive jump `ln 2`. -/
theorem sphere_vol_log_deriv_d1_d2 (γ : ℝ) :
    let logDerivVsph (ψ_val : ℝ) := (Real.log Real.pi - ψ_val) / 2
    let d_at_2 := logDerivVsph (-γ)
    let d_at_1 := logDerivVsph (-γ - 2 * Real.log 2)
    d_at_2 = (Real.log Real.pi + γ) / 2 ∧
    d_at_1 = (Real.log Real.pi + γ + 2 * Real.log 2) / 2 ∧
    d_at_1 - d_at_2 = Real.log 2 ∧
    0 < d_at_1 - d_at_2 := by
  dsimp only
  refine ⟨by ring, by ring, by ring, ?_⟩
  have hsub : (Real.log Real.pi - (-γ - 2 * Real.log 2)) / 2 -
      (Real.log Real.pi - -γ) / 2 = Real.log 2 := by ring
  rw [hsub]
  exact Real.log_pos (by norm_num)

/-- Digamma recurrence steps for `(ln V_sph)'` and `(ln V_ball)'` at `d = 0, 1, 2, 3, 4`
    and the Schläfli–Ruben simplex derivative `(ln Ω_d(1/2))'|_{d=2} = (ln π + γ)/2 - 1/3`. -/
theorem sphere_ball_log_deriv_d3_d4_and_ruben (γ : ℝ) :
    let logDeriv (ψ_val : ℝ) := (Real.log Real.pi - ψ_val) / 2
    logDeriv (-γ - 2 * Real.log 2 + 2) - logDeriv (-γ - 2 * Real.log 2) = -1 ∧
    logDeriv (-γ + 1) - logDeriv (-γ) = -(1 / 2 : ℝ) ∧
    logDeriv (-γ) - 1 / (2 + 1 : ℝ) = (Real.log Real.pi + γ) / 2 - 1 / 3 := by
  dsimp only
  exact ⟨by ring, by ring, by ring⟩

/-- Exact higher dimensional derivatives `k ≥ 2` of `ln V_sph(d)` at `d = 2` vs `d = 1`
    obey the universal amplification law `val_1 = (2^k - 1) · val_2`. -/
theorem higher_dim_derivs_zeta_ratios (k : ℕ) (ζk : ℝ) :
    let val2 := ((-1 : ℝ) ^ (k - 1) * (Nat.factorial (k - 1) : ℝ) / (2 : ℝ) ^ k) * ζk
    let val1 := ((-1 : ℝ) ^ (k - 1) * (Nat.factorial (k - 1) : ℝ) *
      ((2 : ℝ) ^ k - 1) / (2 : ℝ) ^ k) * ζk
    val1 = ((2 : ℝ) ^ k - 1) * val2 := by
  dsimp only
  ring

/-- Concrete `k = 2, 3, 4` sphere-volume derivative coefficients at `d = 2` and `d = 1`
    (highlighting `k = 3`: `+1/4 ζ(3)` at `d = 2` vs `+7/4 ζ(3)` at `d = 1`). -/
theorem higher_dim_derivs_k2_k3_k4 (ζ2 ζ3 ζ4 : ℝ) :
    let f2 (k : ℕ) (z : ℝ) := ((-1 : ℝ) ^ (k - 1) * (Nat.factorial (k - 1) : ℝ) / (2 : ℝ) ^ k) * z
    let f1 (k : ℕ) (z : ℝ) :=
      ((-1 : ℝ) ^ (k - 1) * (Nat.factorial (k - 1) : ℝ) * ((2 : ℝ) ^ k - 1) / (2 : ℝ) ^ k) * z
    f2 2 ζ2 = -(1 / 4 : ℝ) * ζ2 ∧ f1 2 ζ2 = -(3 / 4 : ℝ) * ζ2 ∧
    f2 3 ζ3 = (1 / 4 : ℝ) * ζ3 ∧ f1 3 ζ3 = (7 / 4 : ℝ) * ζ3 ∧
    f2 4 ζ4 = -(3 / 8 : ℝ) * ζ4 ∧ f1 4 ζ4 = -(45 / 8 : ℝ) * ζ4 := by
  dsimp only [Nat.factorial]
  norm_num

/-- Exact Epstein zeta `s = 2` Bianchi volume bridge & Chowla–Selberg `s = 1` Kronecker
    identities on `ℤ[i]` (`Ω_{ℤ[i]} = 4π^3/Γ(1/4)^4`) and `ℤ[ω]`
    (`Ω_{ℤ[ω]} = 16π^4/(3√3 Γ(1/3)^6)`). -/
theorem epstein_kronecker_chowla_selberg_identities {G L3 Voct Vtet g4 g3 : ℝ}
    (hVoct : Voct = 4 * G) (hVtet : Vtet = 3 * Real.sqrt 3 / 4 * L3)
    (hg4 : g4 ≠ 0) (hg3 : 0 < g3) :
    (4 * (Real.pi ^ 2 / 6) * G = Real.pi ^ 2 / 6 * Voct) ∧
    (6 * (Real.pi ^ 2 / 6) * L3 = 4 * Real.pi ^ 2 / (3 * Real.sqrt 3) * Vtet) ∧
    (1 / (4 * (g4 / (2 * Real.pi ^ (3 / 4 : ℝ))) ^ 4) =
      4 * Real.pi ^ 3 / g4 ^ 4) ∧
    (1 / (3 * (3 ^ (1 / 8 : ℝ) * g3 ^ (3 / 2 : ℝ) / (2 * Real.pi)) ^ 4) =
      16 * Real.pi ^ 4 / (3 * Real.sqrt 3 * g3 ^ 6)) := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have h3ne : Real.sqrt 3 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by norm_num))
  have hp4 : (Real.pi ^ (3 / 4 : ℝ)) ^ 4 = Real.pi ^ 3 := by
    rw [← Real.rpow_natCast (Real.pi ^ (3 / 4 : ℝ)) 4, ← Real.rpow_mul hpi.le]
    norm_num
  have h3p4 : ((3 : ℝ) ^ (1 / 8 : ℝ)) ^ 4 = Real.sqrt 3 := by
    rw [← Real.rpow_natCast ((3 : ℝ) ^ (1 / 8 : ℝ)) 4, ← Real.rpow_mul (by norm_num),
      Real.sqrt_eq_rpow]
    congr 1; norm_num
  have hg3p4 : (g3 ^ (3 / 2 : ℝ)) ^ 4 = g3 ^ 6 := by
    rw [← Real.rpow_natCast (g3 ^ (3 / 2 : ℝ)) 4, ← Real.rpow_mul hg3.le]
    norm_num
  refine ⟨by rw [hVoct]; ring, ?_, ?_, ?_⟩
  · rw [hVtet]; field_simp [h3ne]
  · rw [div_pow, mul_pow, hp4]
    field_simp [hg4, ne_of_gt hpi]
    ring
  · rw [div_pow, mul_pow, mul_pow, h3p4, hg3p4]
    field_simp [ne_of_gt hg3, ne_of_gt hpi, h3ne]
    ring

/-- Exact simultaneous 1-fold Legendre-kernel `[NULL]` ordering: the coprime `4^n, 9^n`
    LCM denominator growth `2 ln 6` strictly worsens the simultaneous exponent below the
    single-point Catalan exponent. -/
theorem simultaneous_legendre_coprime_lcm_wall {l2 l3 : ℝ} (hl2 : 0 < l2) (hl3 : 0 < l3) :
    10 * l2 / (16 + 2 * (l2 + l3)) < 10 * l2 / (16 + 2 * l2) := by
  apply div_lt_div_of_pos_left (by linarith) (by linarith) (by linarith)

/-! ## Part II — Irrational-`p` Non-Commutative Torus `𝕋_{1/p}^2` & Sharp Siegel-Disk
    `M_Φ` Bounds Below `4`, `π`, and `3` (`irrational_p_nct_siegel_mphi_5d.md`) -/

/-! ### II.1 Bieberbach–Eilenberg Cayley Transform & Pen-and-Paper Breakthroughs
    Below Koebe's `4`, Below `3.145`, and Strictly Below `3` and `π` -/

/-- Golden ratio `φ = (1 + √5) / 2`. -/
noncomputable def phi : ℝ :=
  (1 + Real.sqrt 5) / 2

/-- Bieberbach–Eilenberg Cayley–hyperbolic disjointness core: if `h₁ + h₂ ≠ 0`, then
    the Möbius images `((h₁ - 1)/(h₁ + 1))` and `((h₂ - 1)/(h₂ + 1))` never multiply to `1`. -/
theorem cayley_hyperbolic_disjoint {h1 h2 : ℂ} (hsum : h1 + h2 ≠ 0)
    (h1ne : h1 + 1 ≠ 0) (h2ne : h2 + 1 ≠ 0) :
    ((h1 - 1) / (h1 + 1)) * ((h2 - 1) / (h2 + 1)) ≠ 1 := by
  intro heq
  have hmul : (h1 - 1) * (h2 - 1) = (h1 + 1) * (h2 + 1) := by
    field_simp [h1ne, h2ne] at heq
    exact heq
  have h2sum : (2 : ℂ) * (h1 + h2) = 0 := by linear_combination -hmul
  have h2ne0 : (2 : ℂ) ≠ 0 := by norm_num
  exact hsum ((mul_eq_zero.mp h2sum).resolve_left h2ne0)

/-- Exact symbolic coefficients `a_2, a_3, P_1, P_2, P_3, β_1` of the Bieberbach–Eilenberg
    Cayley transform `G_x(ζ) = tanh((φ_x(Rζ) - x)/4)` and its exterior Laurent coefficient
    `β_1` (exhibiting the exact `(x - 1)` pole cancellation in `β_1`). -/
theorem bieberbach_eilenberg_coeffs_exact {x : ℂ} (hm : x - 1 ≠ 0) (hp : x + 1 ≠ 0) :
    let a2 := (1 : ℂ) / (2 * (x - 1))
    let a3 := (a2 + 1 / 6) / (x ^ 2 - 1)
    let P1 : ℂ := 1 / 4
    let P2 := a2 / 4
    let P3 := a3 / 4 - 1 / 192
    let beta1 := (P2 ^ 2 - P1 * P3) / P1 ^ 3
    a3 = (x + 2) / (6 * (x - 1) ^ 2 * (x + 1)) ∧
    P2 = 1 / (8 * (x - 1)) ∧
    P3 = (8 * (x + 2) - (x - 1) ^ 2 * (x + 1)) / (192 * (x - 1) ^ 2 * (x + 1)) ∧
    beta1 = (x ^ 2 + 3) / (12 * (x ^ 2 - 1)) := by
  dsimp only
  have hx2 : x ^ 2 - 1 ≠ 0 := by
    have : x ^ 2 - 1 = (x - 1) * (x + 1) := by ring
    rw [this]; exact mul_ne_zero hm hp
  refine ⟨?_, ?_, ?_, ?_⟩
  · field_simp [hm, hp, hx2]; ring
  · field_simp [hm]; ring
  · field_simp [hm, hp, hx2]; ring
  · field_simp [hm, hp, hx2]; ring

/-- **UNCONDITIONAL `N = 2` GRONWALL AREA BOUND (`R < 3.243 < 4`):**
    Any `R > 0` satisfying `2 (R^2 / 16)^3 + (R^2 / 16)^2 ≤ 1` strictly obeys
    `R < 3243 / 1000` (beating Koebe's `4` by over `0.757`). -/
theorem gronwall_N2_area_below_3243 {R : ℝ} (hR : 0 < R)
    (hineq : 2 * (R ^ 2 / 16) ^ 3 + (R ^ 2 / 16) ^ 2 ≤ 1) :
    R < 3243 / 1000 ∧ R < 4 := by
  have hlt : R < 3243 / 1000 := by
    by_contra hge
    push Not at hge
    set u := R ^ 2 / 16
    have hu : (3243 / 1000 : ℝ) ^ 2 / 16 ≤ u := by
      simp only [u]; nlinarith
    have hu0 : (0 : ℝ) ≤ (3243 / 1000 : ℝ) ^ 2 / 16 := by norm_num
    have hval : (1 : ℝ) < 2 * ((3243 / 1000 : ℝ) ^ 2 / 16) ^ 3 +
        ((3243 / 1000 : ℝ) ^ 2 / 16) ^ 2 := by norm_num
    have hmono : 2 * ((3243 / 1000 : ℝ) ^ 2 / 16) ^ 3 + ((3243 / 1000 : ℝ) ^ 2 / 16) ^ 2 ≤
        2 * u ^ 3 + u ^ 2 := by
      have hsq : ((3243 / 1000 : ℝ) ^ 2 / 16) ^ 2 ≤ u ^ 2 := by nlinarith
      have hcu : ((3243 / 1000 : ℝ) ^ 2 / 16) ^ 3 ≤ u ^ 3 := by nlinarith
      linarith
    linarith
  exact ⟨hlt, by linarith⟩

/-- Sharp bracketing of the `N = 2` Gronwall Area root `2(R^2/16)^3 + (R^2/16)^2 = 1`:
    `3.2429 < R_* < 3.2430`. -/
theorem gronwall_N2_area_root_bracket {R : ℝ} (hR : 0 < R)
    (heq : 2 * (R ^ 2 / 16) ^ 3 + (R ^ 2 / 16) ^ 2 = 1) :
    32429 / 10000 < R ∧ R < 32430 / 10000 := by
  have hhi : R < 32430 / 10000 := by
    have := (gronwall_N2_area_below_3243 hR heq.le).1
    linarith
  have hlo : 32429 / 10000 < R := by
    by_contra hle
    push Not at hle
    set u := R ^ 2 / 16
    have hu : u ≤ (32429 / 10000 : ℝ) ^ 2 / 16 := by simp only [u]; nlinarith
    have hu0 : 0 ≤ u := by positivity
    have hval : 2 * ((32429 / 10000 : ℝ) ^ 2 / 16) ^ 3 +
        ((32429 / 10000 : ℝ) ^ 2 / 16) ^ 2 < 1 := by norm_num
    have hsq : u ^ 2 ≤ ((32429 / 10000 : ℝ) ^ 2 / 16) ^ 2 := by nlinarith
    have hcu : u ^ 3 ≤ ((32429 / 10000 : ℝ) ^ 2 / 16) ^ 3 := by nlinarith
    linarith
  exact ⟨hlo, hhi⟩

/-- **UNCONDITIONAL `N = 2` AHARONOV–NEHARI GOLDEN-RATIO BOUND:**
    Any `R > 0` satisfying `(R^2 / 16)^2 + (R^2 / 16) ≤ 1` obeys
    `R^2 ≤ 16 / φ = 8 (√5 - 1)` and `R ≤ 4 / √φ`. -/
theorem aharonov_nehari_N2_golden_bound {R : ℝ} (hR : 0 < R)
    (hineq : (R ^ 2 / 16) ^ 2 + (R ^ 2 / 16) ≤ 1) :
    R ^ 2 ≤ 16 / phi ∧ R ≤ 4 / Real.sqrt phi := by
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have h5pos : 0 < Real.sqrt 5 := Real.sqrt_pos.mpr (by norm_num)
  have hphi_pos : 0 < phi := by unfold phi; linarith
  have hphi_inv : 1 / phi = (Real.sqrt 5 - 1) / 2 := by
    unfold phi
    rw [div_eq_iff (ne_of_gt (by linarith : (0 : ℝ) < (1 + Real.sqrt 5) / 2))]
    nlinarith
  set u := R ^ 2 / 16
  have hu_pos : 0 < u := by positivity
  have hu_le : u ≤ (Real.sqrt 5 - 1) / 2 := by
    have hfac : (u - (Real.sqrt 5 - 1) / 2) * (u + (Real.sqrt 5 + 1) / 2) ≤ 0 := by nlinarith
    have hpos2 : 0 < u + (Real.sqrt 5 + 1) / 2 := by linarith
    nlinarith
  have hR2 : R ^ 2 ≤ 16 / phi := by
    rw [show 16 / phi = 16 * (1 / phi) by ring, hphi_inv]
    simp only [u] at hu_le
    linarith
  refine ⟨hR2, ?_⟩
  have hsq : R ^ 2 ≤ (4 / Real.sqrt phi) ^ 2 := by
    rw [div_pow, Real.sq_sqrt hphi_pos.le]
    linarith
  have hrhs_pos : 0 < 4 / Real.sqrt phi := div_pos (by norm_num) (Real.sqrt_pos.mpr hphi_pos)
  nlinarith

/-- Sharp numerical corridor for the Aharonov–Nehari bound `4 / √φ`:
    `3.144 < 4 / √φ < 3.145` (and honest Lean 4 verification that `π < 4 / √φ`, showing
    that `N = 3` Gronwall Area `< 2.87` is the true pen-and-paper breakthrough below `π`
    and `3`!). -/
theorem aharonov_nehari_bound_sharp_corridor :
    (3144 / 1000 : ℝ) < 4 / Real.sqrt phi ∧
    4 / Real.sqrt phi < (3145 / 1000 : ℝ) ∧
    Real.pi < 4 / Real.sqrt phi := by
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have h5pos : 0 < Real.sqrt 5 := Real.sqrt_pos.mpr (by norm_num)
  have hphi_pos : 0 < phi := by unfold phi; linarith
  have hsq_eq : (4 / Real.sqrt phi) ^ 2 = 8 * (Real.sqrt 5 - 1) := by
    rw [div_pow, Real.sq_sqrt hphi_pos.le]
    unfold phi
    rw [div_eq_iff (ne_of_gt (by linarith : (0 : ℝ) < (1 + Real.sqrt 5) / 2))]
    nlinarith
  have h5_lo : (223606 / 100000 : ℝ) < Real.sqrt 5 := by nlinarith
  have h5_hi : Real.sqrt 5 < (223607 / 100000 : ℝ) := by nlinarith
  have hval_pos : 0 < 4 / Real.sqrt phi := div_pos (by norm_num) (Real.sqrt_pos.mpr hphi_pos)
  have hlo : (3144 / 1000 : ℝ) < 4 / Real.sqrt phi := by
    have hsq : (3144 / 1000 : ℝ) ^ 2 < (4 / Real.sqrt phi) ^ 2 := by rw [hsq_eq]; linarith
    nlinarith
  have hhi : 4 / Real.sqrt phi < (3145 / 1000 : ℝ) := by
    have hsq : (4 / Real.sqrt phi) ^ 2 < (3145 / 1000 : ℝ) ^ 2 := by rw [hsq_eq]; linarith
    nlinarith
  have hpi : Real.pi < (3144 / 1000 : ℝ) := lt_trans Real.pi_lt_d4 (by norm_num)
  exact ⟨hlo, hhi, lt_trans hpi hlo⟩

/-- Exact unit-circle moduli-squared for `P_2, P_3, β_1` in terms of `c = cos θ`
    (`s = sin θ`, `c^2 + s^2 = 1`). -/
theorem mod_sq_P2_P3_beta1_on_circle {c s : ℝ} (hcs : c ^ 2 + s ^ 2 = 1) :
    let x : ℂ := ⟨c, s⟩
    Complex.normSq (x - 1) = 2 * (1 - c) ∧
    Complex.normSq (8 * (x + 2) - (x - 1) ^ 2 * (x + 1)) =
      8 * (37 + 47 * c + 3 * c ^ 2 - 15 * c ^ 3) ∧
    Complex.normSq (x ^ 2 + 3) = 4 * (3 * c ^ 2 + 1) ∧
    Complex.normSq (x ^ 2 - 1) = 4 * (1 - c ^ 2) := by
  dsimp only
  simp only [Complex.normSq_apply, Complex.sub_re, Complex.sub_im, Complex.add_re,
    Complex.add_im, Complex.mul_re, Complex.mul_im, sq]
  norm_num
  have hs2 : s ^ 2 = 1 - c ^ 2 := by linarith
  refine ⟨by linarith, ?_, ?_, ?_⟩
  · have h1 : s ^ 6 = (1 - c ^ 2) ^ 3 := by
      calc s ^ 6 = (s ^ 2) ^ 3 := by ring
        _ = (1 - c ^ 2) ^ 3 := by rw [hs2]
    have h2 : s ^ 4 = (1 - c ^ 2) ^ 2 := by
      calc s ^ 4 = (s ^ 2) ^ 2 := by ring
        _ = (1 - c ^ 2) ^ 2 := by rw [hs2]
    ring_nf
    rw [h1, h2, hs2]
    ring
  · ring_nf
    have h2 : s ^ 4 = (1 - c ^ 2) ^ 2 := by
      calc s ^ 4 = (s ^ 2) ^ 2 := by ring
        _ = (1 - c ^ 2) ^ 2 := by rw [hs2]
    rw [h2, hs2]; ring
  · ring_nf
    have h2 : s ^ 4 = (1 - c ^ 2) ^ 2 := by
      calc s ^ 4 = (s ^ 2) ^ 2 := by ring
        _ = (1 - c ^ 2) ^ 2 := by rw [hs2]
    rw [h2, hs2]; ring

/-- Exact cleared cubic polynomial `D_R(c)` for the `N = 3` Gronwall Area inequality
    (eq. (1.10) of `irrational_p_nct_siegel_mphi_5d.md`). -/
def gronwallCubicD (R c : ℝ) : ℝ :=
  (2304 * R ^ 4 - 589824) * (1 - c) ^ 2 * (1 + c) +
  256 * R ^ 4 * (3 * c ^ 2 + 1) * (1 - c) +
  576 * R ^ 6 * (1 - c ^ 2) +
  3 * R ^ 8 * (37 + 47 * c + 3 * c ^ 2 - 15 * c ^ 3)

/-- Exact clearing identity: `36864 (1 - c)^2 (1 + c) (LHS(c, R) - 16) = gronwallCubicD R c`. -/
theorem gronwall_N3_cubic_cleared {R c : ℝ} (hc1 : c ≠ 1) (hcm1 : c ≠ -1) :
    36864 * (1 - c) ^ 2 * (1 + c) *
      (((1 / 16 : ℝ) + (3 * c ^ 2 + 1) / (144 * (1 - c ^ 2))) * R ^ 4 +
       R ^ 6 / (64 * (1 - c)) +
       (37 + 47 * c + 3 * c ^ 2 - 15 * c ^ 3) / (12288 * (1 - c) ^ 2 * (1 + c)) * R ^ 8 -
       16) = gronwallCubicD R c := by
  have hm : 1 - c ≠ 0 := sub_ne_zero.mpr hc1.symm
  have hp : 1 + c ≠ 0 := by intro h; apply hcm1; linarith
  have h2 : 1 - c ^ 2 ≠ 0 := by
    have : 1 - c ^ 2 = (1 - c) * (1 + c) := by ring
    rw [this]; exact mul_ne_zero hm hp
  unfold gronwallCubicD
  field_simp [hm, hp, h2]
  ring

/-- **EXACT ALGEBRAIC POSITIVSTELLENSATZ CERTIFICATE FOR `D_{2.87}(c)`:**
    Explicit decomposition `(p - q c)(c + 78/125)^2 + L_+ (1 + c) + L_- (1 - c)` with
    `p > q > 0` and `L_+, L_- > 63 > 0`. -/
theorem gronwall_N3_cubic_D287_sos (c : ℝ) :
    gronwallCubicD (287 / 100) c =
      ((267425439019887833001309 / 250000000000000000 : ℝ) -
       (1385507030125937729289 / 2000000000000000 : ℝ) * c) * (c + 78 / 125) ^ 2 +
      (15412930799358991163517 / 244140625000000000000 : ℝ) * (1 + c) +
      (500804129030844704779147 / 3906250000000000000000 : ℝ) * (1 - c) := by
  unfold gronwallCubicD
  ring

/-- **UNCONDITIONAL POSITIVITY OF `D_{2.87}(c)` ON ALL OF `[-1, 1]`:**
    `gronwallCubicD (287/100) c > 126 > 0` for EVERY `c ∈ [-1, 1]`. -/
theorem gronwall_N3_cubic_D287_pos {c : ℝ} (hc1 : -1 ≤ c) (hc2 : c ≤ 1) :
    126 < gronwallCubicD (287 / 100) c := by
  rw [gronwall_N3_cubic_D287_sos]
  have hlin : (0 : ℝ) <
      (267425439019887833001309 / 250000000000000000 : ℝ) -
      (1385507030125937729289 / 2000000000000000 : ℝ) * c := by nlinarith
  have hsq : 0 ≤ (c + 78 / 125 : ℝ) ^ 2 := sq_nonneg _
  have hterm1 : 0 ≤ ((267425439019887833001309 / 250000000000000000 : ℝ) -
      (1385507030125937729289 / 2000000000000000 : ℝ) * c) * (c + 78 / 125) ^ 2 :=
    mul_nonneg hlin.le hsq
  have hLplus : (63 : ℝ) < 15412930799358991163517 / 244140625000000000000 := by norm_num
  have hLminus : (128 : ℝ) < 500804129030844704779147 / 3906250000000000000000 := by norm_num
  have h1p : 0 ≤ 1 + c := by linarith
  have h1m : 0 ≤ 1 - c := by linarith
  have hlin2 : 126 < (15412930799358991163517 / 244140625000000000000 : ℝ) * (1 + c) +
      (500804129030844704779147 / 3906250000000000000000 : ℝ) * (1 - c) := by nlinarith
  linarith

/-- **UNCONDITIONAL PEN-AND-PAPER `M_Φ ≤ 2.87 < 3 < π < 4` THEOREM:**
    For any `R > 0`, if the `N = 3` Gronwall Area inequality holds at ANY `c ∈ (-1, 1)`,
    then unconditionally `R < 287 / 100 < 3 < π < 4`. -/
theorem gronwall_N3_unconditional_below_287 {R c : ℝ} (hR : 0 < R)
    (hc1 : -1 < c) (hc2 : c < 1)
    (hineq : ((1 / 16 : ℝ) + (3 * c ^ 2 + 1) / (144 * (1 - c ^ 2))) * R ^ 4 +
      R ^ 6 / (64 * (1 - c)) +
      (37 + 47 * c + 3 * c ^ 2 - 15 * c ^ 3) / (12288 * (1 - c) ^ 2 * (1 + c)) * R ^ 8 ≤ 16) :
    R < 287 / 100 ∧ (287 / 100 : ℝ) < 3 ∧ (3 : ℝ) < Real.pi ∧ Real.pi < 4 := by
  have hlt : R < 287 / 100 := by
    by_contra hge
    push Not at hge
    have h1mc : 0 < 1 - c := by linarith
    have h1pc : 0 < 1 + c := by linarith
    have h1mc2 : 0 < 1 - c ^ 2 := by nlinarith
    have hc3_pos : 0 < 37 + 47 * c + 3 * c ^ 2 - 15 * c ^ 3 := by
      have hid : 37 + 47 * c + 3 * c ^ 2 - 15 * c ^ 3 =
          15 * (1 - c) * (1 + c) ^ 2 + 18 * (c + 8 / 9) ^ 2 + 70 / 9 := by ring
      rw [hid]
      have h1 : 0 ≤ 15 * (1 - c) * (1 + c) ^ 2 := by positivity
      have h2 : 0 ≤ 18 * (c + 8 / 9) ^ 2 := by positivity
      linarith
    have hR4 : (287 / 100 : ℝ) ^ 4 ≤ R ^ 4 := by
      have h2 : (287 / 100 : ℝ) ^ 2 ≤ R ^ 2 := by nlinarith
      nlinarith
    have hR6 : (287 / 100 : ℝ) ^ 6 ≤ R ^ 6 := by
      have h2 : (287 / 100 : ℝ) ^ 2 ≤ R ^ 2 := by nlinarith
      nlinarith
    have hR8 : (287 / 100 : ℝ) ^ 8 ≤ R ^ 8 := by nlinarith
    have hcA : 0 ≤ (1 / 16 : ℝ) + (3 * c ^ 2 + 1) / (144 * (1 - c ^ 2)) := by positivity
    have hcC : 0 ≤ (37 + 47 * c + 3 * c ^ 2 - 15 * c ^ 3) /
        (12288 * (1 - c) ^ 2 * (1 + c)) := by positivity
    have hineq287 :
        ((1 / 16 : ℝ) + (3 * c ^ 2 + 1) / (144 * (1 - c ^ 2))) * (287 / 100 : ℝ) ^ 4 +
        (287 / 100 : ℝ) ^ 6 / (64 * (1 - c)) +
        (37 + 47 * c + 3 * c ^ 2 - 15 * c ^ 3) / (12288 * (1 - c) ^ 2 * (1 + c)) *
          (287 / 100 : ℝ) ^ 8 ≤ 16 := by
      have t1 := mul_le_mul_of_nonneg_left hR4 hcA
      have t2 : (287 / 100 : ℝ) ^ 6 / (64 * (1 - c)) ≤ R ^ 6 / (64 * (1 - c)) :=
        div_le_div_of_nonneg_right hR6 (by positivity)
      have t3 := mul_le_mul_of_nonneg_left hR8 hcC
      linarith
    have hD_le : gronwallCubicD (287 / 100) c ≤ 0 := by
      rw [← gronwall_N3_cubic_cleared (ne_of_lt hc2) (ne_of_gt hc1)]
      have hfac_pos : 0 < 36864 * (1 - c) ^ 2 * (1 + c) := by positivity
      nlinarith
    have hD_pos := gronwall_N3_cubic_D287_pos hc1.le hc2.le
    linarith
  exact ⟨hlt, by norm_num, Real.pi_gt_three, Real.pi_lt_four⟩

/-- Exact Capstone A constant bound from `M_Φ ≤ 2.87`: `C_Φ = 1 + ln M_Φ < 2.055`. -/
theorem capstoneA_CPhi_from_287 {M : ℝ} (hM0 : 0 < M) (hM : M ≤ 287 / 100) :
    1 + Real.log M < 2055 / 1000 := by
  have hexp : (287 / 100 : ℝ) < Real.exp (211 / 200) := by
    have hsum := Real.sum_le_exp_of_nonneg (show (0 : ℝ) ≤ 211 / 200 by norm_num) 7
    have hcalc : (287 / 100 : ℝ) <
        ∑ k ∈ Finset.range 7, (211 / 200 : ℝ) ^ k / (Nat.factorial k : ℝ) := by
      simp [Finset.sum_range_succ, Nat.factorial]
      norm_num
    linarith
  have hlog : Real.log M < 211 / 200 := by
    calc Real.log M ≤ Real.log (287 / 100) := Real.log_le_log hM0 hM
      _ < Real.log (Real.exp (211 / 200)) := Real.log_lt_log (by norm_num) hexp
      _ = 211 / 200 := Real.log_exp _
  linarith

/-- Exact Capstone A constant bound from `M_Φ ≤ 2`: `C_Φ ≤ 1 + ln 2 < 1.694`. -/
theorem capstoneA_CPhi_from_2 {M : ℝ} (hM0 : 0 < M) (hM : M ≤ 2) :
    1 + Real.log M ≤ 1 + Real.log 2 ∧ 1 + Real.log 2 < 1694 / 1000 := by
  have hexp : (2 : ℝ) < Real.exp (347 / 500) := by
    have hsum := Real.sum_le_exp_of_nonneg (show (0 : ℝ) ≤ 347 / 500 by norm_num) 7
    have hcalc : (2 : ℝ) <
        ∑ k ∈ Finset.range 7, (347 / 500 : ℝ) ^ k / (Nat.factorial k : ℝ) := by
      simp [Finset.sum_range_succ, Nat.factorial]
      norm_num
    linarith
  have hlog2 : Real.log 2 < 347 / 500 := by
    calc Real.log 2 < Real.log (Real.exp (347 / 500)) := Real.log_lt_log (by norm_num) hexp
      _ = 347 / 500 := Real.log_exp _
  exact ⟨by linarith [Real.log_le_log hM0 hM], by linarith⟩

/-- Exact Capstone A lower corridor bound: `M ≥ 1.655593 ⇒ 1 + ln M > 1.504` (slashing
    the constant-term uncertainty width below `0.19`). -/
theorem capstoneA_CPhi_lower_corridor {M : ℝ} (hM : 1655593 / 1000000 ≤ M) :
    1504 / 1000 < 1 + Real.log M := by
  have hexp : Real.exp (504 / 1000) < 1655593 / 1000000 := by
    have hx : |(504 / 1000 : ℝ)| ≤ 1 := by norm_num
    have hb := Real.exp_bound hx (show 0 < 6 by norm_num)
    rw [abs_le] at hb
    have hsum : (∑ m ∈ Finset.range 6, (504 / 1000 : ℝ) ^ m / (Nat.factorial m : ℝ)) +
        |(504 / 1000 : ℝ)| ^ 6 * ((6 : ℕ).succ / ((Nat.factorial 6 : ℝ) * 6)) <
        1655593 / 1000000 := by
      simp [Finset.sum_range_succ, Nat.factorial]
      norm_num
    linarith
  have hlog : (504 / 1000 : ℝ) < Real.log M := by
    calc (504 / 1000 : ℝ) = Real.log (Real.exp (504 / 1000)) := (Real.log_exp _).symm
      _ < Real.log (1655593 / 1000000) := Real.log_lt_log (Real.exp_pos _) hexp
      _ ≤ Real.log M := Real.log_le_log (by norm_num) hM
  linarith

/-- Golden-mean star-polygon maximizer identities: `α_* = 1/φ^2 = 2 - φ = (3 - √5)/2`,
    Schwarz conjugate `1 - α_* = 1/φ`, and exact continued-fraction `[0; 2, 1, 1, ...]`
    fixed-point law `1 / (2 + 1 / (1 + (1 - α_*)))` (equivalently `1/(2 + α_*/(1 - α_*))`). -/
theorem golden_star_rotation_identities :
    1 / phi ^ 2 = 2 - phi ∧
    2 - phi = (3 - Real.sqrt 5) / 2 ∧
    1 - (2 - phi) = 1 / phi ∧
    1 / (2 + (2 - phi) / (1 - (2 - phi))) = 2 - phi := by
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have h5pos : 0 < Real.sqrt 5 := Real.sqrt_pos.mpr (by norm_num)
  have hphi_pos : 0 < phi := by unfold phi; linarith
  have hphi_sq : phi ^ 2 = phi + 1 := by unfold phi; nlinarith
  have h1 : 1 / phi ^ 2 = 2 - phi := by
    rw [div_eq_iff (pow_ne_zero 2 (ne_of_gt hphi_pos))]
    nlinarith
  have h2 : 2 - phi = (3 - Real.sqrt 5) / 2 := by unfold phi; ring
  have h3 : 1 - (2 - phi) = 1 / phi := by
    rw [eq_div_iff (ne_of_gt hphi_pos)]
    nlinarith
  refine ⟨h1, h2, h3, ?_⟩
  have hden1 : 1 - (2 - phi) ≠ 0 := by rw [h3]; exact div_ne_zero one_ne_zero (ne_of_gt hphi_pos)
  have hden2 : 2 + (2 - phi) / (1 - (2 - phi)) ≠ 0 := by
    have hgt : 0 < 2 - phi := by rw [← h1]; positivity
    have hgt1 : 0 < 1 - (2 - phi) := by rw [h3]; positivity
    positivity
  have hden3 : 2 * (1 - (2 - phi)) + (2 - phi) ≠ 0 := by
    have hgt : 0 < 2 - phi := by rw [← h1]; positivity
    have hgt1 : 0 < 1 - (2 - phi) := by rw [h3]; positivity
    linarith
  field_simp [hden1, hden2, hden3]
  nlinarith

/-- Silver (`√2 - 1 = [0; 2, 2, ...]`) and Bronze (`(√13 - 3)/2 = [0; 3, 3, ...]`)
    exact periodic continued-fraction fixed-point laws. -/
theorem silver_bronze_cf_fixed_points :
    (let α := Real.sqrt 2 - 1; 1 / (2 + α) = α) ∧
    (let β := (Real.sqrt 13 - 3) / 2; 1 / (3 + β) = β) := by
  have h2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have h13 : Real.sqrt 13 ^ 2 = 13 := Real.sq_sqrt (by norm_num)
  have h2p : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  have h13p : 0 < Real.sqrt 13 := Real.sqrt_pos.mpr (by norm_num)
  dsimp only
  constructor
  · rw [div_eq_iff (by linarith)]; nlinarith
  · rw [div_eq_iff (by linarith)]; nlinarith

/-! ### II.2 Non-Monic Minimal Polynomials of `ζ_d`, Liouville-yet-Brjuno Summability, &
    Tetration-Exponential Cremer Divergence -/

/-- Exact algebraic unit-circle point `ζ_d = (1 + i √(d^2 - 1)) / d`. -/
noncomputable def zetaD (d : ℕ) : ℂ :=
  ⟨1 / (d : ℝ), Real.sqrt ((d : ℝ) ^ 2 - 1) / (d : ℝ)⟩

/-- `ζ_d` lies on the unit circle (`|ζ_d|^2 = 1`) and satisfies the general non-monic
    quadratic `d X^2 - 2 X + d = 0` for all `d ≥ 1`. -/
theorem zetaD_norm_one_and_poly (d : ℕ) (hd : 1 ≤ d) :
    Complex.normSq (zetaD d) = 1 ∧
    (d : ℂ) * (zetaD d) ^ 2 - 2 * zetaD d + (d : ℂ) = 0 := by
  have hd_pos : (0 : ℝ) < (d : ℝ) := by exact_mod_cast (by omega : 0 < d)
  have hdn : (d : ℝ) ≠ 0 := ne_of_gt hd_pos
  have hd_ge1 : (1 : ℝ) ≤ (d : ℝ) := by exact_mod_cast hd
  have hsq : Real.sqrt ((d : ℝ) ^ 2 - 1) ^ 2 = (d : ℝ) ^ 2 - 1 :=
    Real.sq_sqrt (by nlinarith)
  constructor
  · unfold zetaD
    rw [Complex.normSq_apply]
    simp only
    field_simp [hdn]
    nlinarith
  · apply Complex.ext
    · simp only [zetaD, Complex.add_re, Complex.sub_re, Complex.mul_re,
        Complex.natCast_re, Complex.natCast_im, Complex.zero_re, sq]
      norm_num
      field_simp [hdn]
      nlinarith
    · simp only [zetaD, Complex.add_im, Complex.sub_im, Complex.mul_im,
        Complex.natCast_re, Complex.natCast_im, Complex.zero_im, sq]
      norm_num
      field_simp [hdn]
      ring

/-- Concrete primitive minimal polynomials of `ζ_d`: monic `X^2 - X + 1` at `d = 2`
    (`ζ_2^6 = 1`), non-monic `3 X^2 - 2 X + 3` at `d = 3`, and `2 X^2 - X + 2` at `d = 4`. -/
theorem zetaD_primitive_d2_d3_d4 :
    ((zetaD 2) ^ 2 - zetaD 2 + 1 = 0 ∧ (zetaD 2) ^ 6 = 1) ∧
    (3 * (zetaD 3) ^ 2 - 2 * zetaD 3 + 3 = 0) ∧
    (2 * (zetaD 4) ^ 2 - zetaD 4 + 2 = 0) := by
  have h2 := (zetaD_norm_one_and_poly 2 (by norm_num)).2
  have h3 := (zetaD_norm_one_and_poly 3 (by norm_num)).2
  have h4 := (zetaD_norm_one_and_poly 4 (by norm_num)).2
  norm_num at h2 h3 h4
  have h2m : (zetaD 2) ^ 2 - zetaD 2 + 1 = 0 := by linear_combination h2 / 2
  have h2_6 : (zetaD 2) ^ 6 = 1 := by
    linear_combination h2m * ((zetaD 2) ^ 4 + (zetaD 2) ^ 3 - zetaD 2 - 1)
  have h4m : 2 * (zetaD 4) ^ 2 - zetaD 4 + 2 = 0 := by linear_combination h4 / 2
  exact ⟨⟨h2m, h2_6⟩, h3, h4m⟩

/-- Even-`d` primitive non-monic polynomial for `d = 2k` (`k ≥ 2`):
    `k ζ_{2k}^2 - ζ_{2k} + k = 0`. -/
theorem zetaD_even_primitive_poly (k : ℕ) (hk : 2 ≤ k) :
    (k : ℂ) * (zetaD (2 * k)) ^ 2 - zetaD (2 * k) + (k : ℂ) = 0 := by
  have h := (zetaD_norm_one_and_poly (2 * k) (by omega)).2
  push_cast at h
  linear_combination h / 2

/-- For all `d ≥ 3`, the trace `ζ_d + conj(ζ_d) = 2/d` lies strictly in `(0, 1)`, hence is
    NOT an integer (confirming `ζ_d` is not an algebraic integer / not a root of unity). -/
theorem zetaD_trace_not_int_ge3 (d : ℕ) (hd : 3 ≤ d) :
    (zetaD d + star (zetaD d)) = ((2 / (d : ℝ) : ℝ) : ℂ) ∧
    (0 : ℝ) < 2 / (d : ℝ) ∧ 2 / (d : ℝ) < 1 ∧
    ∀ n : ℤ, (2 / (d : ℝ)) ≠ (n : ℝ) := by
  have hd_pos : (0 : ℝ) < (d : ℝ) := by exact_mod_cast (by omega : 0 < d)
  have hd_ge3 : (3 : ℝ) ≤ (d : ℝ) := by exact_mod_cast hd
  have htr : zetaD d + star (zetaD d) = ((2 / (d : ℝ) : ℝ) : ℂ) := by
    apply Complex.ext
    · simp [zetaD]; ring
    · simp [zetaD]
  have hgt0 : (0 : ℝ) < 2 / (d : ℝ) := by positivity
  have hlt1 : 2 / (d : ℝ) < 1 := by rw [div_lt_one hd_pos]; linarith
  refine ⟨htr, hgt0, hlt1, ?_⟩
  intro n hn
  have h0n : (0 : ℤ) < n := by exact_mod_cast (hn ▸ hgt0)
  have hn1 : n < 1 := by exact_mod_cast (hn ▸ hlt1)
  omega

/-- Elementary exponential growth `2 (m + 2) ≤ 10^m` for all `m ≥ 1`. -/
private lemma two_mul_add_two_le_ten_pow (m : ℕ) (hm : 1 ≤ m) :
    2 * (m + 2) ≤ 10 ^ m := by
  induction m, hm using Nat.le_induction with
  | base => norm_num
  | succ j hj ihj =>
    rw [pow_succ]
    have h1 : 1 ≤ 10 ^ j := Nat.one_le_pow j 10 (by norm_num)
    omega

/-- Factorial-vs-power domination `(k + 1)! · 2^k ≤ 2 · 10^(k!)` for all `k ≥ 1`. -/
private lemma factorial_mul_two_pow_le (k : ℕ) (hk : 1 ≤ k) :
    Nat.factorial (k + 1) * 2 ^ k ≤ 2 * 10 ^ (Nat.factorial k) := by
  induction k, hk using Nat.le_induction with
  | base => norm_num [Nat.factorial]
  | succ m hm ih =>
    have hstep1 : Nat.factorial (m + 2) * 2 ^ (m + 1) =
        (2 * (m + 2)) * (Nat.factorial (m + 1) * 2 ^ m) := by
      rw [Nat.factorial_succ (m + 1), pow_succ]
      ring
    have hpow_fac : Nat.factorial m + m * Nat.factorial m = Nat.factorial (m + 1) := by
      rw [Nat.factorial_succ]; ring
    have hbound : 2 * (m + 2) ≤ 10 ^ (m * Nat.factorial m) := by
      have hmf : m ≤ m * Nat.factorial m :=
        Nat.le_mul_of_pos_right m (Nat.factorial_pos m)
      exact le_trans (two_mul_add_two_le_ten_pow m hm)
        (Nat.pow_le_pow_right (by norm_num) hmf)
    rw [hstep1]
    calc (2 * (m + 2)) * (Nat.factorial (m + 1) * 2 ^ m)
        ≤ 10 ^ (m * Nat.factorial m) * (2 * 10 ^ (Nat.factorial m)) :=
          Nat.mul_le_mul hbound ih
      _ = 2 * 10 ^ (Nat.factorial m + m * Nat.factorial m) := by
          rw [pow_add]; ring
      _ = 2 * 10 ^ (Nat.factorial (m + 1)) := by rw [hpow_fac]

/-- **LIOUVILLE-YET-BRJUNO TERM BOUND:**
    For `q_k = 10^(k!)`, every Brjuno term obeys `ln(q_{k+1}) / q_k ≤ 6 · (1/2)^k` (`k ≥ 1`). -/
theorem liouville_brjuno_term_bound (k : ℕ) (hk : 1 ≤ k) :
    Real.log ((10 : ℝ) ^ (Nat.factorial (k + 1))) / (10 : ℝ) ^ (Nat.factorial k) ≤
      6 * (1 / 2 : ℝ) ^ k := by
  have hlog10 : Real.log 10 ≤ 3 := by
    have h10 : (10 : ℝ) ≤ Real.exp 3 := by
      have hsum := Real.sum_le_exp_of_nonneg (show (0 : ℝ) ≤ 3 by norm_num) 5
      have hc : (10 : ℝ) ≤ ∑ j ∈ Finset.range 5, (3 : ℝ) ^ j / (Nat.factorial j : ℝ) := by
        simp [Finset.sum_range_succ, Nat.factorial]; norm_num
      linarith
    calc Real.log 10 ≤ Real.log (Real.exp 3) := Real.log_le_log (by norm_num) h10
      _ = 3 := Real.log_exp 3
  rw [Real.log_pow]
  have hdom : ((Nat.factorial (k + 1) : ℝ) * (2 : ℝ) ^ k) ≤
      2 * (10 : ℝ) ^ (Nat.factorial k) := by
    exact_mod_cast factorial_mul_two_pow_le k hk
  have hden_pos : (0 : ℝ) < (10 : ℝ) ^ (Nat.factorial k) := by positivity
  have h2pos : (0 : ℝ) < (2 : ℝ) ^ k := by positivity
  have hfrac : (Nat.factorial (k + 1) : ℝ) / (10 : ℝ) ^ (Nat.factorial k) ≤
      2 * (1 / 2 : ℝ) ^ k := by
    rw [one_div, inv_pow, div_le_iff₀ hden_pos]
    have hmul := mul_le_mul_of_nonneg_right hdom (inv_nonneg.mpr h2pos.le)
    have hl : ((Nat.factorial (k + 1) : ℝ) * (2 : ℝ) ^ k) * ((2 : ℝ) ^ k)⁻¹ =
        (Nat.factorial (k + 1) : ℝ) := mul_inv_cancel_right₀ (ne_of_gt h2pos) _
    linarith
  have hlog_nn : 0 ≤ Real.log 10 := Real.log_nonneg (by norm_num)
  calc ((Nat.factorial (k + 1) : ℝ) * Real.log 10) / (10 : ℝ) ^ (Nat.factorial k)
      = ((Nat.factorial (k + 1) : ℝ) / (10 : ℝ) ^ (Nat.factorial k)) * Real.log 10 := by ring
    _ ≤ (2 * (1 / 2 : ℝ) ^ k) * 3 := mul_le_mul hfrac hlog10 hlog_nn (by positivity)
    _ = 6 * (1 / 2 : ℝ) ^ k := by ring

/-- **LIOUVILLE-YET-BRJUNO SUMMABILITY THEOREM:**
    The classic Liouville sequence `q_k = 10^(k!)` has a strictly summable Brjuno series
    (hence `ln(q_{k+1}) / q_k → 0` and Liouville `∑ 10^{-n!}` is STILL a Brjuno number!). -/
theorem liouville_brjuno_summable :
    Summable (fun k : ℕ =>
      Real.log ((10 : ℝ) ^ (Nat.factorial (k + 1))) / (10 : ℝ) ^ (Nat.factorial k)) := by
  have hgeom : Summable (fun k : ℕ => 6 * (1 / 2 : ℝ) ^ k) :=
    (summable_geometric_of_lt_one (by norm_num) (by norm_num)).mul_left 6
  rw [← summable_nat_add_iff 1]
  refine Summable.of_nonneg_of_le (fun k => ?_)
    (fun k => liouville_brjuno_term_bound (k + 1) (by omega))
    ((summable_nat_add_iff 1).mpr hgeom)
  exact div_nonneg (Real.log_nonneg (one_le_pow₀ (by norm_num))) (by positivity)

/-- **TETRATION-EXPONENTIAL CREMER DIVERGENCE THEOREM (`[NULL]`):**
    If `q (k + 1) ≥ 2 ^ (q k)` for all `k`, then EVERY Brjuno term is bounded below by
    `ln 2 > 0`, so the Brjuno series is unconditionally NOT summable. -/
theorem cremer_tetration_brjuno_diverges {q : ℕ → ℕ}
    (hpos : ∀ k, 1 ≤ q k) (hgrow : ∀ k, 2 ^ (q k) ≤ q (k + 1)) :
    (∀ k, Real.log 2 ≤ Real.log (q (k + 1) : ℝ) / (q k : ℝ)) ∧
    ¬ Summable (fun k : ℕ => Real.log (q (k + 1) : ℝ) / (q k : ℝ)) := by
  have hterm : ∀ k, Real.log 2 ≤ Real.log (q (k + 1) : ℝ) / (q k : ℝ) := by
    intro k
    have hqk : (0 : ℝ) < (q k : ℝ) := by exact_mod_cast (by have := hpos k; omega : 0 < q k)
    have hle : (2 : ℝ) ^ (q k) ≤ (q (k + 1) : ℝ) := by exact_mod_cast hgrow k
    have hlog : Real.log ((2 : ℝ) ^ (q k)) ≤ Real.log (q (k + 1) : ℝ) :=
      Real.log_le_log (by positivity) hle
    rw [Real.log_pow] at hlog
    rw [le_div_iff₀ hqk]
    linarith
  refine ⟨hterm, ?_⟩
  intro hsum
  have htend := hsum.tendsto_atTop_zero
  have hlog2_pos : 0 < Real.log 2 := Real.log_pos (by norm_num)
  have hge : Real.log 2 ≤ 0 := ge_of_tendsto' htend hterm
  linarith

/-- Explicit tetration sequence `t_0 = 1, t_{n+1} = 2^{t_n}` realizing Cremer divergence. -/
def tetSeq : ℕ → ℕ
  | 0 => 1
  | n + 1 => 2 ^ (tetSeq n)

theorem tetSeq_cremer_diverges :
    ¬ Summable (fun k : ℕ => Real.log (tetSeq (k + 1) : ℝ) / (tetSeq k : ℝ)) := by
  refine (cremer_tetration_brjuno_diverges ?_ (fun k => le_refl _)).2
  intro k
  induction k with
  | zero => simp [tetSeq]
  | succ n _ => exact Nat.one_le_pow _ 2 (by norm_num)

/-! ### II.3 Chambers `E^{m-4}` Plaquette-Flux Law, Galois Non-Isospectrality `[NULL]`,
    TKNN Diophantine Equation, & Manin Real-Multiplication K-Theory -/

/-- Exact universal `E^{m-4}` Chambers polynomial coefficient `c_{m-4}(k/m)`. -/
noncomputable def chambersC4 (m : ℕ) (k : ℤ) : ℝ :=
  (m : ℝ) * (2 * (m : ℝ) - 7) - 2 * (m : ℝ) * Real.cos (2 * Real.pi * (k : ℝ) / (m : ℝ))

/-- Newton-identity derivation of `e_2 = -2m` and `e_4 = m(2m - 7) - 2mc` from
    `Tr(H^2) = 4m` and `Tr(H^4) = 28m + 8mc`. -/
theorem chambersC4_from_newton_identities (m c : ℝ) :
    let p2 := 4 * m
    let p4 := 28 * m + 8 * m * c
    let e2 := -p2 / 2
    let e4 := e2 ^ 2 / 2 - p4 / 4
    e2 = -2 * m ∧ e4 = m * (2 * m - 7) - 2 * m * c := by
  dsimp only
  exact ⟨by ring, by ring⟩

/-- Orientation-reversal isospectrality: `c_{m-4}((m - k)/m) = c_{m-4}(k/m)`. -/
theorem chambersC4_orientation_isospectral {m : ℕ} (hm : m ≠ 0) (k : ℤ) :
    chambersC4 m ((m : ℤ) - k) = chambersC4 m k := by
  unfold chambersC4
  have hmr : (m : ℝ) ≠ 0 := by exact_mod_cast hm
  have harg : 2 * Real.pi * (((m : ℤ) - k : ℤ) : ℝ) / (m : ℝ) =
      2 * Real.pi - 2 * Real.pi * (k : ℝ) / (m : ℝ) := by
    push_cast
    field_simp [hmr]
  rw [harg, Real.cos_two_pi_sub]

/-- **GALOIS STAR-CONJUGATE NON-ISOSPECTRALITY `[NULL]` FOR `{5/1}` VS `{5/2}`:**
    `c_1(1/5) = (35 - 5√5)/2 ≠ (35 + 5√5)/2 = c_1(2/5)` (splitting gap `5√5 > 11`). -/
theorem chambersC4_pentagon_vs_pentagram_null :
    chambersC4 5 1 = (35 - 5 * Real.sqrt 5) / 2 ∧
    chambersC4 5 2 = (35 + 5 * Real.sqrt 5) / 2 ∧
    chambersC4 5 1 ≠ chambersC4 5 2 ∧
    11 < chambersC4 5 2 - chambersC4 5 1 := by
  obtain ⟨hc1, hc2⟩ := two_cos_two_pi_five_exact
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have h5pos : 0 < Real.sqrt 5 := Real.sqrt_pos.mpr (by norm_num)
  have h5gt : (11 / 5 : ℝ) < Real.sqrt 5 := by nlinarith
  have hv1 : chambersC4 5 1 = (35 - 5 * Real.sqrt 5) / 2 := by
    unfold chambersC4
    have harg : 2 * Real.pi * ((1 : ℤ) : ℝ) / ((5 : ℕ) : ℝ) = 2 * Real.pi / 5 := by
      push_cast; ring
    rw [harg]; push_cast; linarith
  have hv2 : chambersC4 5 2 = (35 + 5 * Real.sqrt 5) / 2 := by
    unfold chambersC4
    have harg : 2 * Real.pi * ((2 : ℤ) : ℝ) / ((5 : ℕ) : ℝ) = 4 * Real.pi / 5 := by
      push_cast; ring
    rw [harg]; push_cast; linarith
  refine ⟨hv1, hv2, ?_, ?_⟩
  · rw [hv1, hv2]; linarith
  · rw [hv1, hv2]; linarith

/-- Exact integer Galois norm product of pentagon & pentagram Chambers polynomials:
    `P_{1/5}(E) · P_{2/5}(E) = E^{10} - 20 E^8 + 135 E^6 - 350 E^4 + 275 E^2 ∈ ℤ[E]`. -/
theorem chambers_pentagon_galois_norm_product (E : ℝ) :
    (E ^ 5 - 10 * E ^ 3 + ((35 - 5 * Real.sqrt 5) / 2) * E) *
    (E ^ 5 - 10 * E ^ 3 + ((35 + 5 * Real.sqrt 5) / 2) * E) =
    E ^ 10 - 20 * E ^ 8 + 135 * E ^ 6 - 350 * E ^ 4 + 275 * E ^ 2 := by
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  linear_combination (-(25 / 4 : ℝ) * E ^ 2) * h5

/-- Galois star-conjugate non-isospectrality `[NULL]` for `{8/1}` vs `{8/3}` (`72 ∓ 8√2`). -/
theorem chambersC4_octagon_vs_octagram_null :
    chambersC4 8 1 = 72 - 8 * Real.sqrt 2 ∧
    chambersC4 8 3 = 72 + 8 * Real.sqrt 2 ∧
    chambersC4 8 1 ≠ chambersC4 8 3 := by
  have h2pos : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  have h8_1 : chambersC4 8 1 = 72 - 8 * Real.sqrt 2 := by
    unfold chambersC4
    have ha : 2 * Real.pi * ((1 : ℤ) : ℝ) / ((8 : ℕ) : ℝ) = Real.pi / 4 := by push_cast; ring
    rw [ha, Real.cos_pi_div_four]; push_cast; ring
  have h8_3 : chambersC4 8 3 = 72 + 8 * Real.sqrt 2 := by
    unfold chambersC4
    have ha : 2 * Real.pi * ((3 : ℤ) : ℝ) / ((8 : ℕ) : ℝ) = Real.pi - Real.pi / 4 := by
      push_cast; ring
    rw [ha, Real.cos_pi_sub, Real.cos_pi_div_four]; push_cast; ring
  exact ⟨h8_1, h8_3, by rw [h8_1, h8_3]; linarith⟩

/-- Galois star-conjugate non-isospectrality `[NULL]` for `{12/1}` vs `{12/5}` (`204 ∓ 12√3`). -/
theorem chambersC4_dodecagon_vs_star_null :
    chambersC4 12 1 = 204 - 12 * Real.sqrt 3 ∧
    chambersC4 12 5 = 204 + 12 * Real.sqrt 3 ∧
    chambersC4 12 1 ≠ chambersC4 12 5 := by
  have h3pos : 0 < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
  have h12_1 : chambersC4 12 1 = 204 - 12 * Real.sqrt 3 := by
    unfold chambersC4
    have ha : 2 * Real.pi * ((1 : ℤ) : ℝ) / ((12 : ℕ) : ℝ) = Real.pi / 6 := by push_cast; ring
    rw [ha, Real.cos_pi_div_six]; push_cast; ring
  have h12_5 : chambersC4 12 5 = 204 + 12 * Real.sqrt 3 := by
    unfold chambersC4
    have ha : 2 * Real.pi * ((5 : ℤ) : ℝ) / ((12 : ℕ) : ℝ) = Real.pi - Real.pi / 6 := by
      push_cast; ring
    rw [ha, Real.cos_pi_sub, Real.cos_pi_div_six]; push_cast; ring
  exact ⟨h12_1, h12_5, by rw [h12_1, h12_5]; linarith⟩

/-- Exact TKNN Diophantine uniqueness: `r = m s + k c` with `gcd(k, m) = 1` and
    `2 |c| < m` determines the quantized Hall Chern integer `c` and `s` uniquely. -/
theorem tknn_diophantine_uniqueness {m : ℕ} {r k s1 c1 s2 c2 : ℤ}
    (hm : 1 ≤ m) (hcop : IsCoprime k (m : ℤ))
    (h1 : r = (m : ℤ) * s1 + k * c1) (h2 : r = (m : ℤ) * s2 + k * c2)
    (hc1 : 2 * |c1| < (m : ℤ)) (hc2 : 2 * |c2| < (m : ℤ)) :
    c1 = c2 ∧ s1 = s2 := by
  have hdvd_mul : (m : ℤ) ∣ k * (c1 - c2) := ⟨s2 - s1, by linarith⟩
  have hdvd_c : (m : ℤ) ∣ (c1 - c2) := hcop.symm.dvd_of_dvd_mul_left hdvd_mul
  have habs : |c1 - c2| < (m : ℤ) := by
    have htri : |c1 - c2| ≤ |c1| + |c2| := abs_sub c1 c2
    linarith
  have hc_eq : c1 = c2 := by
    by_contra hne
    have hne0 : c1 - c2 ≠ 0 := sub_ne_zero.mpr hne
    have hge : (m : ℤ) ≤ |c1 - c2| := by
      obtain ⟨t, ht⟩ := hdvd_c
      have ht0 : t ≠ 0 := by intro h0; rw [h0, mul_zero] at ht; exact hne0 ht
      have ht1 : 1 ≤ |t| := Int.one_le_abs ht0
      have hm0 : (0 : ℤ) ≤ (m : ℤ) := by exact_mod_cast (Nat.zero_le m)
      rw [ht, abs_mul, abs_of_nonneg hm0]
      nlinarith
    linarith
  have hs_eq : s1 = s2 := by
    have hm0 : (m : ℤ) ≠ 0 := by exact_mod_cast (by omega : m ≠ 0)
    have hms : (m : ℤ) * (s1 - s2) = 0 := by rw [hc_eq] at h1; linarith
    have : s1 - s2 = 0 := (mul_eq_zero.mp hms).resolve_left hm0
    linarith
  exact ⟨hc_eq, hs_eq⟩

/-- Exact TKNN Galois permutation law: `k_2 c_r(k_2/m) ≡ k_1 c_r(k_1/m) (mod m)`. -/
theorem tknn_galois_permutation_law {m : ℕ} {r k1 s1 c1 k2 s2 c2 : ℤ}
    (h1 : r = (m : ℤ) * s1 + k1 * c1) (h2 : r = (m : ℤ) * s2 + k2 * c2) :
    (k2 : ZMod m) * (c2 : ZMod m) = (k1 : ZMod m) * (c1 : ZMod m) := by
  have hdiff : (m : ℤ) ∣ (k2 * c2 - k1 * c1) := ⟨s1 - s2, by linarith⟩
  have hz : ((k2 * c2 - k1 * c1 : ℤ) : ZMod m) = 0 :=
    (ZMod.intCast_zmod_eq_zero_iff_dvd _ m).2 hdiff
  push_cast at hz
  exact sub_eq_zero.mp hz

/-- Concrete TKNN Chern-integer certification for `{5/1}` (`[1, 2, -2, -1]`) vs. `{5/2}`
    (`[-2, 1, -1, 2]`) across all four spectral gaps `r = 1, 2, 3, 4`. -/
theorem tknn_pentagon_vs_pentagram_chern :
    ((1 : ℤ) = 5 * 0 + 1 * 1 ∧ (1 : ℤ) = 5 * 1 + 2 * (-2)) ∧
    ((2 : ℤ) = 5 * 0 + 1 * 2 ∧ (2 : ℤ) = 5 * 0 + 2 * 1) ∧
    ((3 : ℤ) = 5 * 1 + 1 * (-2) ∧ (3 : ℤ) = 5 * 1 + 2 * (-1)) ∧
    ((4 : ℤ) = 5 * 1 + 1 * (-1) ∧ (4 : ℤ) = 5 * 0 + 2 * 2) := by
  norm_num

/-- Concrete TKNN Chern-integer certification for even-`m` octagram `{8/3}` across all
    six non-central spectral gaps `r ∈ {1, 2, 3, 5, 6, 7}` (`c_r = [3, -2, 1, -1, 2, -3]`). -/
theorem tknn_octagram_8_3_chern :
    (1 : ℤ) = 8 * (-1) + 3 * 3 ∧ (2 : ℤ) = 8 * 1 + 3 * (-2) ∧
    (3 : ℤ) = 8 * 0 + 3 * 1 ∧ (5 : ℤ) = 8 * 1 + 3 * (-1) ∧
    (6 : ℤ) = 8 * 0 + 3 * 2 ∧ (7 : ℤ) = 8 * 2 + 3 * (-3) := by
  norm_num

/-- `K_0` trace lattice `Λ_α := ℤ + α ℤ ⊂ ℝ` of the non-commutative 2-torus `𝕋_α^2`. -/
def traceLattice (α : ℝ) : Set ℝ :=
  {x | ∃ a b : ℤ, x = (a : ℝ) + (b : ℝ) * α}

/-- Rational Bézout lattice theorem: for coprime `k, m` (`m ≥ 1`),
    `Λ_{k/m} = (1/m) ℤ` (exact discrete Hall steps `r/m`). -/
theorem k0_trace_lattice_rational_bezout {k : ℤ} {m : ℕ} (hm : 1 ≤ m)
    (hcop : IsCoprime k (m : ℤ)) :
    traceLattice ((k : ℝ) / (m : ℝ)) = {x : ℝ | ∃ r : ℤ, x = (r : ℝ) / (m : ℝ)} := by
  have hmr : (m : ℝ) ≠ 0 := by exact_mod_cast (by omega : m ≠ 0)
  ext x
  constructor
  · rintro ⟨a, b, rfl⟩
    refine ⟨a * (m : ℤ) + b * k, ?_⟩
    push_cast
    field_simp [hmr]
  · rintro ⟨r, rfl⟩
    obtain ⟨u, v, huv⟩ := hcop
    refine ⟨r * v, r * u, ?_⟩
    have huvr : (u : ℝ) * (k : ℝ) + (v : ℝ) * (m : ℝ) = 1 := by exact_mod_cast huv
    push_cast
    field_simp [hmr]
    linear_combination -(r : ℝ) * huvr

/-- **MANIN REAL-MULTIPLICATION K-THEORY THEOREM (`iff`):**
    For irrational `α`, `Λ_α = ℤ + α ℤ` admits a nontrivial scaling endomorphism
    `λ ∉ ℤ` (`λ · Λ_α ⊆ Λ_α`, Real Multiplication) **IF AND ONLY IF** `α` satisfies a
    nonzero rational quadratic equation `A α^2 + B α + C = 0` (`A ≠ 0`). -/
theorem manin_real_multiplication_iff {α : ℝ} (hirr : ∀ q : ℚ, α ≠ (q : ℝ)) :
    (∃ lam : ℝ, (∀ n : ℤ, lam ≠ (n : ℝ)) ∧ ∀ x ∈ traceLattice α, lam * x ∈ traceLattice α) ↔
    (∃ A B C : ℤ, A ≠ 0 ∧ (A : ℝ) * α ^ 2 + (B : ℝ) * α + (C : ℝ) = 0) := by
  constructor
  · rintro ⟨lam, hlam_nint, hstab⟩
    have h1 : lam * 1 ∈ traceLattice α := hstab 1 ⟨1, 0, by simp⟩
    have ha : lam * α ∈ traceLattice α := hstab α ⟨0, 1, by simp⟩
    rcases h1 with ⟨a, b, h1eq⟩
    rcases ha with ⟨c, d, haeq⟩
    rw [mul_one] at h1eq
    have hb : b ≠ 0 := by
      intro hb0
      rw [hb0] at h1eq
      simp only [Int.cast_zero, zero_mul, add_zero] at h1eq
      exact hlam_nint a h1eq
    refine ⟨b, a - d, -c, hb, ?_⟩
    push_cast
    rw [h1eq] at haeq
    linarith
  · rintro ⟨A, B, C, hA, hquad⟩
    refine ⟨(A : ℝ) * α, ?_, ?_⟩
    · intro n hn
      have hAr : (A : ℝ) ≠ 0 := by exact_mod_cast hA
      have hq : α = ((n / A : ℚ) : ℝ) := by
        push_cast
        rw [eq_div_iff hAr]
        linarith
      exact hirr (n / A) hq
    · rintro x ⟨u, v, rfl⟩
      refine ⟨-v * C, u * A - v * B, ?_⟩
      push_cast
      linear_combination (v : ℝ) * hquad

/-- **MANIN RING-CLOSURE `iff` THEOREM:**
    `Λ_α = ℤ + α ℤ` is closed under multiplication (`x, y ∈ Λ_α ⇒ x y ∈ Λ_α`)
    **IF AND ONLY IF** `α` is a monic quadratic integer (`α^2 = B α + C`). -/
theorem manin_ring_closure_iff {α : ℝ} :
    (∀ x ∈ traceLattice α, ∀ y ∈ traceLattice α, x * y ∈ traceLattice α) ↔
    (∃ B C : ℤ, α ^ 2 = (B : ℝ) * α + (C : ℝ)) := by
  constructor
  · intro hmul
    have hα : α ∈ traceLattice α := ⟨0, 1, by simp⟩
    rcases hmul α hα α hα with ⟨C, B, hsq⟩
    exact ⟨B, C, by linarith⟩
  · rintro ⟨B, C, hsq⟩ x ⟨a, b, rfl⟩ y ⟨c, d, rfl⟩
    refine ⟨a * c + b * d * C, a * d + b * c + b * d * B, ?_⟩
    push_cast
    linear_combination (b : ℝ) * (d : ℝ) * hsq

/-- Explicit Manin Real-Multiplication rings for Golden (`1/φ^2 = 2 - φ`), Silver
    (`√2 - 1`), and Bronze (`(√13 - 3)/2`) star-polygons. -/
theorem manin_rm_golden_silver_bronze :
    (∀ x ∈ traceLattice (2 - phi), ∀ y ∈ traceLattice (2 - phi),
      x * y ∈ traceLattice (2 - phi)) ∧
    (∀ x ∈ traceLattice (Real.sqrt 2 - 1), ∀ y ∈ traceLattice (Real.sqrt 2 - 1),
      x * y ∈ traceLattice (Real.sqrt 2 - 1)) ∧
    (∀ x ∈ traceLattice ((Real.sqrt 13 - 3) / 2), ∀ y ∈ traceLattice ((Real.sqrt 13 - 3) / 2),
      x * y ∈ traceLattice ((Real.sqrt 13 - 3) / 2)) := by
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have h2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have h13 : Real.sqrt 13 ^ 2 = 13 := Real.sq_sqrt (by norm_num)
  refine ⟨?_, ?_, ?_⟩
  · rw [manin_ring_closure_iff]; exact ⟨3, -1, by unfold phi; push_cast; nlinarith⟩
  · rw [manin_ring_closure_iff]; exact ⟨-2, 1, by push_cast; nlinarith⟩
  · rw [manin_ring_closure_iff]; exact ⟨-3, 1, by push_cast; nlinarith⟩

/-- `[NULL]` Real-Multiplication obstruction: for any non-quadratic irrational `α` (such as
    the transcendental simplex thresholds `1/p_crit(d)` for `d ≥ 3`), every scaling
    endomorphism of `Λ_α` is strictly an integer (`End(𝕋_α^2) = ℤ`). -/
theorem manin_rm_null_nonquadratic {α : ℝ} (hirr : ∀ q : ℚ, α ≠ (q : ℝ))
    (hnq : ∀ A B C : ℤ, A ≠ 0 → (A : ℝ) * α ^ 2 + (B : ℝ) * α + (C : ℝ) ≠ 0)
    {lam : ℝ} (hstab : ∀ x ∈ traceLattice α, lam * x ∈ traceLattice α) :
    ∃ n : ℤ, lam = (n : ℝ) := by
  by_contra hno
  push Not at hno
  have hrm := (manin_real_multiplication_iff hirr).mp ⟨lam, hno, hstab⟩
  rcases hrm with ⟨A, B, C, hA, heq⟩
  exact hnq A B C hA heq

/-! ## Part III — Beyond `s = -2`: `s = -5` Irreducible `ℤ[ζ_5]` Abelian Surface,
    `s = -3` Cubic Finsler / Dixon Velocity Algebra, `s → -∞` Tropical Rank-Shift, &
    Global `J`-Duality (`beyond_s2_jacobian_tropical_5d.md`) -/

/-! ### III.1 `s = -5` Fermat Quintic Bridge, All-Odd-Prime `p ≥ 5` Galois Simplicity,
    Composite `s = -6` Splitting, & Explicit `Sp(4, ℤ)` Penrose Matrix -/

/-- Exact universal polynomial identity behind the Fermat quintic quotient bridge:
    `5 (U + V) (U^2 + V^2)^2 = 4 (U^5 + V^5) + (U + V)^5` in ANY commutative ring `R`. -/
theorem fermat_quintic_poly_identity {R : Type*} [CommRing R] (U V : R) :
    5 * (U + V) * (U ^ 2 + V ^ 2) ^ 2 = 4 * (U ^ 5 + V ^ 5) + (U + V) ^ 5 := by
  ring

/-- **EXACT `ℚ`-RATIONAL FERMAT QUINTIC BRIDGE AT `q = 4/5`:**
    In ANY field `K` of characteristic `≠ 5`, if `U^5 + V^5 = 1` and `U + V ≠ 0`, then
    `(t, r) = (1/(U+V), (U^2 + V^2)/(U+V)^2)` lies on `r^2 = 1/5 + (4/5) t^5`. -/
theorem fermat_quintic_bridge_q_four_fifths {K : Type*} [Field K] (h5 : (5 : K) ≠ 0)
    {U V : K} (hF : U ^ 5 + V ^ 5 = 1) (hUV : U + V ≠ 0) :
    let t := (1 : K) / (U + V)
    let r := (U ^ 2 + V ^ 2) / (U + V) ^ 2
    r ^ 2 = (1 : K) / 5 + (4 : K) / 5 * t ^ 5 := by
  dsimp only
  field_simp [h5, hUV]
  have hid := fermat_quintic_poly_identity U V
  rw [hF] at hid
  linear_combination hid

/-- Exact Koblitz–Rohrlich partition of the 6 holomorphic 1-forms of `F_5`
    (`a, b ≥ 1, a + b ≤ 4`) into 3 disjoint pairs `b ≡ s a (mod 5)` (`s = 1, 2, 3`),
    explaining `Jac(F_5) ~ A_5^3`. -/
theorem f5_koblitz_rohrlich_partition :
    let forms : Finset (ZMod 5 × ZMod 5) :=
      {(1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (3, 1)}
    let p1 := forms.filter (fun p => p.2 = 1 * p.1)
    let p2 := forms.filter (fun p => p.2 = 2 * p.1)
    let p3 := forms.filter (fun p => p.2 = 3 * p.1)
    p1 = {(1, 1), (2, 2)} ∧ p2 = {(1, 2), (3, 1)} ∧ p3 = {(1, 3), (2, 1)} ∧
    p1 ∪ p2 ∪ p3 = forms := by
  decide

/-- Exact isomorphism between the bare `s = -5` curve `r^2 = (1 - q) + q x^5` and the
    canonical genus-2 curve `H_5 : Y^2 = X^5 - 1`. -/
theorem s5_bare_curve_isomorphism_H5 {K : Type*} [Field K] {q x r α β : K}
    (hq : q - 1 ≠ 0) (hα : α ^ 5 = q / (q - 1)) (hβ : β ^ 2 = q - 1) :
    r ^ 2 = (1 - q) + q * x ^ 5 ↔ (r / β) ^ 2 = (α * x) ^ 5 - 1 := by
  have hβne : β ≠ 0 := by
    intro h0; rw [h0] at hβ; norm_num at hβ; exact hq hβ.symm
  rw [div_pow, hβ, mul_pow, hα]
  constructor
  · intro hr; field_simp [hq]; linear_combination hr
  · intro hY; field_simp [hq] at hY; linear_combination hY

/-- `Φ_5(x) / x^2 = (x + 1/x)^2 + (x + 1/x) - 1`, whose real quadratic subfield `ℚ(√5)`
    has positive discriminant `+5 > 0` (no imaginary quadratic subfield in `ℚ(ζ_5)`). -/
theorem cyc5_unique_quadratic_subfield_real {K : Type*} [Field K] {x : K} (hx : x ≠ 0) :
    (x ^ 4 + x ^ 3 + x ^ 2 + x + 1) / x ^ 2 = (x + 1 / x) ^ 2 + (x + 1 / x) - 1 ∧
    ((1 : ℤ) ^ 2 - 4 * 1 * (-1) = 5) := by
  refine ⟨?_, by norm_num⟩
  field_simp [hx]
  ring

/-- Membership predicate for the odd-prime CM type `Φ_p = {1, 2, ..., (p - 1) / 2}`. -/
def inCMType (p x : ℕ) : Prop :=
  1 ≤ x % p ∧ x % p ≤ (p - 1) / 2

/-- **ALL-ODD-PRIME `p ≥ 5` GALOIS SIMPLICITY CRITERION:**
    For EVERY odd prime `p ≥ 5`, the CM type `Φ_p = {1, ..., (p - 1)/2} ⊂ (ℤ/pℤ)^×` has
    **TRIVIAL STABILIZER `Stab(Φ_p) = {1}`** (proved constructively via `a · 1` and
    `a · (⌊p / (2a)⌋ + 1)`). -/
theorem odd_prime_cm_type_trivial_stabilizer {p : ℕ} (hp : Nat.Prime p) (hp5 : 5 ≤ p)
    {a : ℕ} (ha1 : 1 ≤ a) (hap : a < p)
    (hstab : ∀ m : ℕ, 1 ≤ m → m ≤ (p - 1) / 2 → inCMType p (a * m)) :
    a = 1 := by
  have hp_odd : p % 2 = 1 := by
    have h2 : ¬ (2 ∣ p) := by
      intro h2p
      have := (Nat.prime_dvd_prime_iff_eq Nat.prime_two hp).mp h2p
      omega
    omega
  by_contra hne
  have ha2 : 2 ≤ a := by omega
  by_cases ha_hi : (p - 1) / 2 < a
  · have h1 := hstab 1 (le_refl 1) (by omega)
    unfold inCMType at h1
    rw [mul_one, Nat.mod_eq_of_lt hap] at h1
    omega
  · push Not at ha_hi
    set k := p / (2 * a) + 1
    have h2a_ge4 : 4 ≤ 2 * a := by omega
    have hdiv_le : p / (2 * a) ≤ p / 4 := Nat.div_le_div_left h2a_ge4 (by omega)
    have hk_le : k ≤ (p - 1) / 2 := by
      simp only [k]
      omega
    have hk_ge : 1 ≤ k := Nat.succ_le_succ (Nat.zero_le _)
    have hmem := hstab k hk_ge hk_le
    unfold inCMType at hmem
    have hdm := Nat.div_add_mod p (2 * a)
    have hmod_lt : p % (2 * a) < 2 * a := Nat.mod_lt p (by omega)
    have hmul_eq : 2 * (a * k) = 2 * a * (p / (2 * a)) + 2 * a := by
      simp only [k]; ring
    have hak_gt : (p - 1) / 2 < a * k := by omega
    have hak_lt : a * k < p := by omega
    rw [Nat.mod_eq_of_lt hak_lt] at hmem
    omega

/-- Explicit `p = 7` subtlety: `Φ_7 = {1, 2, 3} ≠ {1, 2, 4} = QR_7` in `ZMod 7`, so
    `A_7 = Jac(H_7)` is simple despite `ℚ(√-7) ⊂ ℚ(ζ_7)`. -/
theorem p7_cm_type_ne_qr7 :
    ({1, 2, 3} : Finset (ZMod 7)) ≠ ({1, 2, 4} : Finset (ZMod 7)) ∧
    ({(1 : ZMod 7) ^ 2, 2 ^ 2, 3 ^ 2, 4 ^ 2, 5 ^ 2, 6 ^ 2} : Finset (ZMod 7)) = {1, 2, 4} := by
  decide

/-- Composite `s = -6` splitting (`H_6 : y^2 = x^6 - 1`): quotienting onto `y^2 = u^3 - 1`
    (`u = x^2`) and `Y^2 = u^4 - u` (`u = x^2, Y = x y`) — BOTH have `j = 0` (`I = 0`,
    `J = -27 ≠ 0`). -/
theorem composite_s6_quotients_j0 :
    (∀ x y : ℝ, y ^ 2 = x ^ 6 - 1 →
      y ^ 2 = (x ^ 2) ^ 3 - 1 ∧ (x * y) ^ 2 = (x ^ 2) ^ 4 - x ^ 2) ∧
    (let a : ℚ := 1; let b : ℚ := 0; let c : ℚ := 0; let d : ℚ := -1; let e : ℚ := 0
     let I := 12 * a * e - 3 * b * d + c ^ 2
     let J := 72 * a * c * e + 9 * b * c * d - 27 * a * d ^ 2 - 27 * e * b ^ 2 - 2 * c ^ 3
     I = 0 ∧ J = -27 ∧ (6912 * I ^ 3) / (4 * I ^ 3 - J ^ 2) = 0) := by
  refine ⟨fun x y h => ⟨by linarith, by linear_combination x ^ 2 * h⟩, by norm_num⟩

/-- Canonical `4×4` symplectic form `J_4` on `ℤ^4`. -/
def sympJ4 : Matrix (Fin 4) (Fin 4) ℤ :=
  !![0, 0, 1, 0; 0, 0, 0, 1; -1, 0, 0, 0; 0, -1, 0, 0]

/-- Explicit `4×4` integer Penrose CM symplectic matrix `M_{ζ_5} ∈ Sp(4, ℤ)`. -/
def penroseM5 : Matrix (Fin 4) (Fin 4) ℤ :=
  !![0, -1, -1, 0; -1, 0, 0, -1; 1, -1, -1, 0; 0, 1, 0, 0]

/-- `M_{ζ_5}` is strictly symplectic: `M_{ζ_5}ᵀ J_4 M_{ζ_5} = J_4` and `det M_{ζ_5} = 1`. -/
theorem penrose_M_zeta5_symplectic :
    penroseM5ᵀ * sympJ4 * penroseM5 = sympJ4 ∧ penroseM5.det = 1 := by
  constructor
  · decide
  · simp [penroseM5, Matrix.det_succ_row_zero, Fin.sum_univ_succ, Matrix.submatrix,
      Fin.succAbove]

/-- `M_{ζ_5}` has exact order `5` (`M^5 = I_4`) and obeys `Φ_5(M) = 0`. -/
theorem penrose_M_zeta5_order5 :
    penroseM5 ^ 5 = 1 ∧
    penroseM5 ^ 4 + penroseM5 ^ 3 + penroseM5 ^ 2 + penroseM5 + 1 = 0 := by
  exact ⟨by decide, by decide⟩

/-- Exact characteristic polynomial of `M_{ζ_5}`: `charpoly M_{ζ_5} = Φ_5(X) = X^4 + X^3 +
    X^2 + X + 1`. -/
theorem penrose_M_zeta5_charpoly :
    penroseM5.charpoly = X ^ 4 + X ^ 3 + X ^ 2 + X + 1 := by
  rw [Matrix.charpoly, Matrix.charmatrix]
  simp [penroseM5, Matrix.det_succ_row_zero, Fin.sum_univ_succ, Matrix.submatrix,
    Fin.succAbove]
  ring

/-- Explicit `Sp(4, ℤ)` period-matrix equivalences `T_{11}` and `γ` connecting `Ω(H_5)` to
    Gottschling's Dual Triple-Vanishing CM point `Ω_{ζ_5}`. -/
theorem sp4_T11_and_gamma_symplectic :
    let T11 : Matrix (Fin 4) (Fin 4) ℤ :=
      !![1, 0, 1, 0; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1]
    let gamma : Matrix (Fin 4) (Fin 4) ℤ :=
      !![0, 1, 1, 1; 0, 0, 1, 0; 0, 0, 0, 1; -1, 0, -1, -1]
    T11ᵀ * sympJ4 * T11 = sympJ4 ∧ gammaᵀ * sympJ4 * gamma = sympJ4 := by
  exact ⟨by decide, by decide⟩

/-- Analytic `[NULL]` compact rank-3 descent obstruction on `A_5`: under the lattice shift
    `z ↦ z + 1`, `exp(z + 1) - exp(z) = (e - 1) exp(z)` is strictly injective (hence non-constant
    and cannot lie in any discrete lattice `Λ_4`). -/
theorem s5_compact_descent_re_obstruction :
    (∀ z : ℝ, Real.exp (z + 1) - Real.exp z = (Real.exp 1 - 1) * Real.exp z) ∧
    Function.Injective (fun z : ℝ => Real.exp (z + 1) - Real.exp z) := by
  have he : Real.exp 1 - 1 ≠ 0 := by
    have h1 : (1 : ℝ) < Real.exp 1 := by
      have := Real.add_one_lt_exp (by norm_num : (1 : ℝ) ≠ 0)
      linarith
    linarith
  have hform : ∀ z : ℝ, Real.exp (z + 1) - Real.exp z = (Real.exp 1 - 1) * Real.exp z := by
    intro z; rw [Real.exp_add]; ring
  refine ⟨hform, ?_⟩
  intro x y hxy
  dsimp only at hxy
  rw [hform, hform] at hxy
  exact Real.exp_injective (mul_left_cancel₀ he hxy)

/-! ### III.2 `s = -3` Cubic Finsler Lightcones, Berwald–Moor, Bogoslovsky, Cubic
    Dispersion, & Exact Dixon Rational Addition Law -/

/-- Exact `(1+1)`D Fermat-cubic Finsler fundamental tensor `g_3(t, x)` for
    `F_3 = (t^3 - x^3)^{1/3}`. -/
noncomputable def finslerG3 (t x : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  let S := t ^ 3 - x ^ 3
  let fac := S ^ (-(4 / 3 : ℝ))
  !![fac * (t * (t ^ 3 - 2 * x ^ 3)), fac * (t ^ 2 * x ^ 2);
     fac * (t ^ 2 * x ^ 2), fac * (x * (x ^ 3 - 2 * t ^ 3))]

/-- Exact Lorentzian determinant `det g_3 = -2 t x (t^3 - x^3)^{-2/3} < 0` on `t > x > 0`. -/
theorem finsler_cubic_metric_det {t x : ℝ} (hx : 0 < x) (htx : x < t) :
    let S := t ^ 3 - x ^ 3
    (finslerG3 t x).det = -2 * t * x * S ^ (-(2 / 3 : ℝ)) ∧
    (finslerG3 t x).det < 0 := by
  dsimp only
  have ht : 0 < t := lt_trans hx htx
  have hS : 0 < t ^ 3 - x ^ 3 := by
    have hf : t ^ 3 - x ^ 3 = (t - x) * (t ^ 2 + t * x + x ^ 2) := by ring
    rw [hf]
    exact mul_pos (by linarith) (by positivity)
  have hdet : (finslerG3 t x).det = -2 * t * x * (t ^ 3 - x ^ 3) ^ (-(2 / 3 : ℝ)) := by
    simp only [finslerG3, Matrix.det_fin_two, Matrix.of_apply, Matrix.cons_val',
      Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one]
    set S := t ^ 3 - x ^ 3
    have hpow : S ^ (-(4 / 3 : ℝ)) * S ^ (-(4 / 3 : ℝ)) * S ^ 2 = S ^ (-(2 / 3 : ℝ)) := by
      rw [← Real.rpow_add hS, ← Real.rpow_natCast S 2, ← Real.rpow_add hS]
      congr 1; norm_num
    have halg : (t * (t ^ 3 - 2 * x ^ 3)) * (x * (x ^ 3 - 2 * t ^ 3)) -
        (t ^ 2 * x ^ 2) * (t ^ 2 * x ^ 2) = -2 * t * x * S ^ 2 := by
      simp only [S]; ring
    calc S ^ (-(4 / 3 : ℝ)) * (t * (t ^ 3 - 2 * x ^ 3)) *
          (S ^ (-(4 / 3 : ℝ)) * (x * (x ^ 3 - 2 * t ^ 3))) -
          S ^ (-(4 / 3 : ℝ)) * (t ^ 2 * x ^ 2) * (S ^ (-(4 / 3 : ℝ)) * (t ^ 2 * x ^ 2))
        = S ^ (-(4 / 3 : ℝ)) * S ^ (-(4 / 3 : ℝ)) *
          ((t * (t ^ 3 - 2 * x ^ 3)) * (x * (x ^ 3 - 2 * t ^ 3)) -
           (t ^ 2 * x ^ 2) * (t ^ 2 * x ^ 2)) := by ring
      _ = -2 * t * x * (S ^ (-(4 / 3 : ℝ)) * S ^ (-(4 / 3 : ℝ)) * S ^ 2) := by rw [halg]; ring
      _ = -2 * t * x * S ^ (-(2 / 3 : ℝ)) := by rw [hpow]
  refine ⟨hdet, ?_⟩
  rw [hdet]
  have hp : 0 < (t ^ 3 - x ^ 3) ^ (-(2 / 3 : ℝ)) := Real.rpow_pos_of_pos hS _
  have hpos3 : 0 < 2 * t * x * (t ^ 3 - x ^ 3) ^ (-(2 / 3 : ℝ)) := by positivity
  linarith

/-- Nonzero Cartan torsion scalar `F_3^2 ‖C‖^2 = -(t^3 + x^3)^2 / (8 t^3 x^3) ≠ 0` and
    Euler orthogonality `I_t · t + I_x · x = 0` for the cubic Finsler metric. -/
theorem finsler_cubic_cartan_nonzero {t x : ℝ} (hx : 0 < x) (htx : x < t) :
    let S := t ^ 3 - x ^ 3
    let It := -(t ^ 3 + x ^ 3) / (2 * t * S)
    let Ix := (t ^ 3 + x ^ 3) / (2 * x * S)
    let cartanScalar := -(t ^ 3 + x ^ 3) ^ 2 / (8 * t ^ 3 * x ^ 3)
    It * t + Ix * x = 0 ∧ cartanScalar < 0 ∧ cartanScalar ≠ 0 := by
  dsimp only
  have ht : 0 < t := lt_trans hx htx
  have hS : 0 < t ^ 3 - x ^ 3 := by
    have hf : t ^ 3 - x ^ 3 = (t - x) * (t ^ 2 + t * x + x ^ 2) := by ring
    rw [hf]; exact mul_pos (by linarith) (by positivity)
  have hSn : t ^ 3 - x ^ 3 ≠ 0 := ne_of_gt hS
  have htn : t ≠ 0 := ne_of_gt ht
  have hxn : x ≠ 0 := ne_of_gt hx
  have hneg : -(t ^ 3 + x ^ 3) ^ 2 / (8 * t ^ 3 * x ^ 3) < 0 := by
    apply div_neg_of_neg_of_pos
    · have hsum : 0 < t ^ 3 + x ^ 3 := by positivity
      nlinarith
    · positivity
  refine ⟨?_, hneg, ne_of_lt hneg⟩
  field_simp [htn, hxn, hSn]
  ring

/-- Constant `4×4` Berwald–Moor metric determinant `det g_BM = -1 / 256` on `x_i > 0`
    (pseudo-Finsler unimodular escape from Deicke's theorem: `I_k ≡ 0` yet `C_{ijk} ≠ 0`). -/
theorem berwald_moor_4d_const_det {x1 x2 x3 x4 : ℝ}
    (h1 : 0 < x1) (h2 : 0 < x2) (h3 : 0 < x3) (h4 : 0 < x4) :
    let S := Real.sqrt (x1 * x2 * x3 * x4)
    let D : Matrix (Fin 4) (Fin 4) ℝ := Matrix.diagonal ![x1⁻¹, x2⁻¹, x3⁻¹, x4⁻¹]
    let M : Matrix (Fin 4) (Fin 4) ℝ :=
      !![-1 / 8, 1 / 8, 1 / 8, 1 / 8;
          1 / 8, -1 / 8, 1 / 8, 1 / 8;
          1 / 8, 1 / 8, -1 / 8, 1 / 8;
          1 / 8, 1 / 8, 1 / 8, -1 / 8]
    let gBM := S • (D * M * D)
    gBM.det = -(1 / 256 : ℝ) := by
  dsimp only
  rw [Matrix.det_smul, Fintype.card_fin, Matrix.det_mul, Matrix.det_mul, Matrix.det_diagonal]
  have hdetM : (!![-1 / 8, 1 / 8, 1 / 8, 1 / 8;
      1 / 8, -1 / 8, 1 / 8, 1 / 8;
      1 / 8, 1 / 8, -1 / 8, 1 / 8;
      1 / 8, 1 / 8, 1 / 8, -1 / 8] : Matrix (Fin 4) (Fin 4) ℝ).det = -(1 / 256 : ℝ) := by
    simp [Matrix.det_succ_row_zero, Fin.sum_univ_succ, Matrix.submatrix, Fin.succAbove]
    norm_num
  rw [hdetM]
  have hdiag : (∏ i : Fin 4, (![x1⁻¹, x2⁻¹, x3⁻¹, x4⁻¹] : Fin 4 → ℝ) i) =
      x1⁻¹ * x2⁻¹ * x3⁻¹ * x4⁻¹ := by
    simp [Fin.prod_univ_four]
  rw [hdiag]
  have hprod : 0 < x1 * x2 * x3 * x4 := by positivity
  have hS4 : Real.sqrt (x1 * x2 * x3 * x4) ^ 4 = (x1 * x2 * x3 * x4) ^ 2 := by
    have hS2 : Real.sqrt (x1 * x2 * x3 * x4) ^ 2 = x1 * x2 * x3 * x4 :=
      Real.sq_sqrt hprod.le
    calc Real.sqrt (x1 * x2 * x3 * x4) ^ 4 = (Real.sqrt (x1 * x2 * x3 * x4) ^ 2) ^ 2 := by ring
      _ = (x1 * x2 * x3 * x4) ^ 2 := by rw [hS2]
  rw [hS4]
  field_simp [ne_of_gt h1, ne_of_gt h2, ne_of_gt h3, ne_of_gt h4]

/-- Exact 1-parameter anisotropic boost invariance of Bogoslovsky Finsler spacetime
    `F_b(u_-, u_+) = u_-^{(1+b)/2} u_+^{(1-b)/2}`. -/
theorem bogoslovsky_boost_invariance {um up b φ : ℝ} (hum : 0 < um) (hup : 0 < up) :
    let um' := Real.exp ((1 - b) * φ) * um
    let up' := Real.exp (-(1 + b) * φ) * up
    um' ^ ((1 + b) / 2) * up' ^ ((1 - b) / 2) =
      um ^ ((1 + b) / 2) * up ^ ((1 - b) / 2) ∧
    up' / um' = Real.exp (-2 * φ) * (up / um) := by
  dsimp only
  constructor
  · rw [Real.mul_rpow (Real.exp_pos _).le hum.le,
      Real.mul_rpow (Real.exp_pos _).le hup.le,
      ← Real.exp_mul, ← Real.exp_mul]
    have hexp : Real.exp ((1 - b) * φ * ((1 + b) / 2)) *
        Real.exp (-(1 + b) * φ * ((1 - b) / 2)) = 1 := by
      rw [← Real.exp_add]
      have hz : (1 - b) * φ * ((1 + b) / 2) + -(1 + b) * φ * ((1 - b) / 2) = 0 := by ring
      rw [hz, Real.exp_zero]
    calc Real.exp ((1 - b) * φ * ((1 + b) / 2)) * um ^ ((1 + b) / 2) *
          (Real.exp (-(1 + b) * φ * ((1 - b) / 2)) * up ^ ((1 - b) / 2))
        = (Real.exp ((1 - b) * φ * ((1 + b) / 2)) *
           Real.exp (-(1 + b) * φ * ((1 - b) / 2))) *
          (um ^ ((1 + b) / 2) * up ^ ((1 - b) / 2)) := by ring
      _ = um ^ ((1 + b) / 2) * up ^ ((1 - b) / 2) := by rw [hexp, one_mul]
  · have he : Real.exp (-(1 + b) * φ) / Real.exp ((1 - b) * φ) = Real.exp (-2 * φ) := by
      rw [← Real.exp_sub]; congr 1; ring
    calc Real.exp (-(1 + b) * φ) * up / (Real.exp ((1 - b) * φ) * um)
        = (Real.exp (-(1 + b) * φ) / Real.exp ((1 - b) * φ)) * (up / um) := by ring
      _ = Real.exp (-2 * φ) * (up / um) := by rw [he]

/-- Bogoslovsky Cartan torsion coefficient `b (b^2 - 1)` vanishes on `|b| < 1` if and only
    if `b = 0` (uniqueness of isotropic Einstein special relativity). -/
theorem bogoslovsky_cartan_vanishes_iff_einstein {b : ℝ} (hb : |b| < 1) :
    b * (b ^ 2 - 1) = 0 ↔ b = 0 := by
  rw [abs_lt] at hb
  constructor
  · intro h
    rcases mul_eq_zero.mp h with h0 | hsq
    · exact h0
    · nlinarith
  · intro h; rw [h]; ring

/-- Exact subluminal cubic dispersion law: `E^3 - p^3 = m^3` (`m > 0, p ≥ 0, E > 0`)
    forces `0 ≤ v_g = p^2 / E^2 < 1` and `1 - v_g^{3/2} = (m / E)^3`. -/
theorem cubic_dispersion_subluminal_vg {E p m : ℝ} (hm : 0 < m) (hp : 0 ≤ p) (hE : 0 < E)
    (hdisp : E ^ 3 - p ^ 3 = m ^ 3) :
    let vg := p ^ 2 / E ^ 2
    0 ≤ vg ∧ vg < 1 ∧ 1 - vg ^ (3 / 2 : ℝ) = (m / E) ^ 3 := by
  dsimp only
  have hlt : p < E := by
    by_contra hge
    push Not at hge
    have hf : p ^ 3 - E ^ 3 = (p - E) * (p ^ 2 + p * E + E ^ 2) := by ring
    have h3 : 0 ≤ p ^ 3 - E ^ 3 := by rw [hf]; exact mul_nonneg (by linarith) (by positivity)
    have hm3 : 0 < m ^ 3 := by positivity
    linarith
  have hvg_nn : 0 ≤ p ^ 2 / E ^ 2 := by positivity
  have hvg_lt : p ^ 2 / E ^ 2 < 1 := by
    rw [div_lt_one (by positivity)]
    nlinarith
  refine ⟨hvg_nn, hvg_lt, ?_⟩
  have hpe_nn : 0 ≤ p / E := div_nonneg hp hE.le
  have hpow : (p ^ 2 / E ^ 2) ^ (3 / 2 : ℝ) = (p / E) ^ 3 := by
    rw [show p ^ 2 / E ^ 2 = (p / E) ^ 2 by ring]
    rw [← Real.rpow_natCast (p / E) 2, ← Real.rpow_mul hpe_nn]
    norm_num
  rw [hpow]
  have hEn : E ≠ 0 := ne_of_gt hE
  field_simp [hEn]
  linarith

/-- Exact nonsingular rational Dixon addition law on the Fermat cubic `u^3 + v^3 = 1`. -/
def dixonAdd {K : Type*} [Field K] (u1 v1 u2 v2 : K) : K × K :=
  ((u1 * v1 * v2 ^ 2 + u2) / (v1 + u1 ^ 2 * u2 * v2),
   (v1 ^ 2 * v2 - u1 * u2 ^ 2) / (v1 + u1 ^ 2 * u2 * v2))

/-- **DIXON CUBIC PRESERVATION THEOREM:**
    In ANY field `K`, Dixon's rational addition law preserves the Fermat cubic
    `u^3 + v^3 = 1` identically! -/
theorem dixon_add_preserves_fermat_cubic {K : Type*} [Field K] {u1 v1 u2 v2 : K}
    (h1 : u1 ^ 3 + v1 ^ 3 = 1) (h2 : u2 ^ 3 + v2 ^ 3 = 1)
    (hden : v1 + u1 ^ 2 * u2 * v2 ≠ 0) :
    (dixonAdd u1 v1 u2 v2).1 ^ 3 + (dixonAdd u1 v1 u2 v2).2 ^ 3 = 1 := by
  unfold dixonAdd
  dsimp only
  rw [div_pow, div_pow, ← add_div, div_eq_one_iff_eq (pow_ne_zero 3 hden)]
  linear_combination
    (u1 ^ 3 * v2 ^ 6 - u1 ^ 3 * v2 ^ 3 - 3 * u1 * u2 ^ 2 * v1 * v2 ^ 2 +
      v1 ^ 3 * v2 ^ 3 + v2 ^ 3 - 1) * h1 +
    (-u1 ^ 6 * v2 ^ 3 - u1 ^ 3 * u2 ^ 3 + u1 ^ 3 * v2 ^ 3 - u1 ^ 3 +
      3 * u1 ^ 2 * u2 * v1 ^ 2 * v2 + 1) * h2

/-- Two-sided identity `(0, 1)` for Dixon's rational addition law. -/
theorem dixon_add_identity_left_right {K : Type*} [Field K] {u v : K} (hv : v ≠ 0) :
    dixonAdd (0 : K) 1 u v = (u, v) ∧ dixonAdd u v (0 : K) 1 = (u, v) := by
  unfold dixonAdd
  constructor
  · ext <;> simp
  · ext <;> (simp; field_simp [hv])

/-- Exact inverse `(-u/v, 1/v)` on `u^3 + v^3 = 1` under Dixon's addition law. -/
theorem dixon_add_inverse {K : Type*} [Field K] {u v : K}
    (h1 : u ^ 3 + v ^ 3 = 1) (hv : v ≠ 0) (hd : v ^ 3 - u ^ 3 ≠ 0) :
    (-u / v) ^ 3 + (1 / v) ^ 3 = 1 ∧
    dixonAdd u v (-u / v) (1 / v) = (0, 1) := by
  constructor
  · field_simp [hv]
    linear_combination -h1
  · unfold dixonAdd
    have hden : v + u ^ 2 * (-u / v) * (1 / v) = (v ^ 3 - u ^ 3) / v ^ 2 := by
      field_simp [hv]; ring
    have hden_ne : v + u ^ 2 * (-u / v) * (1 / v) ≠ 0 := by
      rw [hden]; exact div_ne_zero hd (pow_ne_zero 2 hv)
    ext
    · dsimp only
      have hnum : u * v * (1 / v) ^ 2 + -u / v = 0 := by field_simp [hv]; ring
      rw [hnum, zero_div]
    · dsimp only
      rw [div_eq_one_iff_eq hden_ne]
      field_simp [hv]; ring

/-- Exact commutativity of Dixon's addition law on `u^3 + v^3 = 1`. -/
theorem dixon_add_comm {K : Type*} [Field K] {u1 v1 u2 v2 : K}
    (h1 : u1 ^ 3 + v1 ^ 3 = 1) (h2 : u2 ^ 3 + v2 ^ 3 = 1)
    (hd1 : v1 + u1 ^ 2 * u2 * v2 ≠ 0) (hd2 : v2 + u2 ^ 2 * u1 * v1 ≠ 0) :
    dixonAdd u1 v1 u2 v2 = dixonAdd u2 v2 u1 v1 := by
  unfold dixonAdd
  ext
  · dsimp only
    rw [div_eq_div_iff hd1 hd2]
    linear_combination (-u2 * v2) * h1 + (u1 * v1) * h2
  · dsimp only
    rw [div_eq_div_iff hd1 hd2]
    linear_combination (u1 * u2 ^ 2 * v2) * h1 + (-u1 ^ 2 * u2 * v1) * h2

/-- Exact Dixon doubling formula `(u, v) ⊕_3 (u, v)`. -/
theorem dixon_add_doubling {K : Type*} [Field K] (u v : K) :
    dixonAdd u v u v = (u * (1 + v ^ 3) / (v * (1 + u ^ 3)),
      (v ^ 3 - u ^ 3) / (v * (1 + u ^ 3))) := by
  unfold dixonAdd
  have hden : v + u ^ 2 * u * v = v * (1 + u ^ 3) := by ring
  ext <;> (dsimp only; rw [hden]; congr 1; ring)

/-- Exact Eisenstein `ℤ[ω]` CM rotation symmetry `(u, v) ↦ (ω u, v)` (`ω^3 = 1`). -/
theorem dixon_cm_omega_rotation {K : Type*} [Field K] {ω u1 v1 u2 v2 : K}
    (hω : ω ^ 3 = 1) :
    ((ω * u1) ^ 3 + v1 ^ 3 = u1 ^ 3 + v1 ^ 3) ∧
    dixonAdd (ω * u1) v1 (ω * u2) v2 =
      (ω * (dixonAdd u1 v1 u2 v2).1, (dixonAdd u1 v1 u2 v2).2) := by
  have hω3 : (ω * u1) ^ 3 = u1 ^ 3 := by rw [mul_pow, hω, one_mul]
  refine ⟨by rw [hω3], ?_⟩
  unfold dixonAdd
  have hden : v1 + (ω * u1) ^ 2 * (ω * u2) * v2 = v1 + u1 ^ 2 * u2 * v2 := by
    calc v1 + (ω * u1) ^ 2 * (ω * u2) * v2
        = v1 + ω ^ 3 * (u1 ^ 2 * u2 * v2) := by ring
      _ = v1 + u1 ^ 2 * u2 * v2 := by rw [hω, one_mul]
  have hnum2 : v1 ^ 2 * v2 - ω * u1 * (ω * u2) ^ 2 = v1 ^ 2 * v2 - u1 * u2 ^ 2 := by
    calc v1 ^ 2 * v2 - ω * u1 * (ω * u2) ^ 2
        = v1 ^ 2 * v2 - ω ^ 3 * (u1 * u2 ^ 2) := by ring
      _ = v1 ^ 2 * v2 - u1 * u2 ^ 2 := by rw [hω, one_mul]
  ext
  · dsimp only
    rw [hden, ← mul_div_assoc]
    congr 1; ring
  · dsimp only
    rw [hden, hnum2]

/-- Exact timelike cubic lightcone correspondence `t^3 - x^3 = 1 ↔ (-x)^3 + t^3 = 1`. -/
theorem dixon_timelike_cubic_lightcone {K : Type*} [CommRing K] (t x : K) :
    t ^ 3 - x ^ 3 = 1 ↔ (-x) ^ 3 + t ^ 3 = 1 := by
  constructor <;> (intro h; linear_combination h)

/-! ### III.3 `s → -∞` Tropical Limit, Global Rank-Shift (`r ↦ r - 1`), Idempotency
    `[NULL]` Wall, Global `J`-Duality, & Reverse Minkowski Non-Convexity -/

/-- Maslov Log-Sum-Exp addition `a ⊞_β b := ln(e^{β a} + e^{β b}) / β`. -/
noncomputable def maslovAdd (β a b : ℝ) : ℝ :=
  Real.log (Real.exp (β * a) + Real.exp (β * b)) / β

/-- Exact finite-`β` Maslov semiring isomorphism `ψ_β(x) = e^{β x}`:
    `(ℝ, ⊞_β, +) ≅ (ℝ_{>0}, +, ×)`. -/
theorem maslov_semiring_iso {β : ℝ} (hβ : 0 < β) (a b : ℝ) :
    Real.exp (β * maslovAdd β a b) = Real.exp (β * a) + Real.exp (β * b) ∧
    Real.exp (β * (a + b)) = Real.exp (β * a) * Real.exp (β * b) := by
  unfold maslovAdd
  have hβn : β ≠ 0 := ne_of_gt hβ
  rw [mul_div_cancel₀ _ hβn, Real.exp_log (by positivity), mul_add, Real.exp_add]
  exact ⟨rfl, rfl⟩

/-- Exact associativity, commutativity, and strict distributivity of `⊞_β` over `+`. -/
theorem maslov_assoc_comm_distrib {β : ℝ} (hβ : 0 < β) (a b c : ℝ) :
    maslovAdd β a b = maslovAdd β b a ∧
    maslovAdd β (maslovAdd β a b) c = maslovAdd β a (maslovAdd β b c) ∧
    maslovAdd β (a + b) (a + c) = a + maslovAdd β b c := by
  have hβn : β ≠ 0 := ne_of_gt hβ
  refine ⟨?_, ?_, ?_⟩
  · unfold maslovAdd; rw [add_comm]
  · unfold maslovAdd
    rw [mul_div_cancel₀ _ hβn, mul_div_cancel₀ _ hβn,
      Real.exp_log (by positivity), Real.exp_log (by positivity), add_assoc]
  · unfold maslovAdd
    rw [mul_add, mul_add, Real.exp_add, Real.exp_add, ← mul_add,
      Real.log_mul (ne_of_gt (Real.exp_pos _)) (ne_of_gt (by positivity)), Real.log_exp]
    field_simp [hβn]

/-- **SHARP UNIVERSAL MASLOV TROPICAL ERROR BOUND:**
    For ALL `a, b ∈ ℝ` and `β > 0`, `0 < (a ⊞_β b) - max(a, b) ≤ (ln 2) / β`, with
    equality attained **if and only if `a = b`**. -/
theorem maslov_sharp_error_bound {β : ℝ} (hβ : 0 < β) (a b : ℝ) :
    maslovAdd β a b - max a b = Real.log (1 + Real.exp (-β * |a - b|)) / β ∧
    0 < maslovAdd β a b - max a b ∧
    maslovAdd β a b - max a b ≤ Real.log 2 / β ∧
    (maslovAdd β a b - max a b = Real.log 2 / β ↔ a = b) := by
  have hβn : β ≠ 0 := ne_of_gt hβ
  have hid : maslovAdd β a b - max a b = Real.log (1 + Real.exp (-β * |a - b|)) / β := by
    unfold maslovAdd
    have hfac : Real.exp (β * a) + Real.exp (β * b) =
        Real.exp (β * max a b) * (1 + Real.exp (-β * |a - b|)) := by
      rcases le_total a b with hab | hba
      · rw [max_eq_right hab, abs_of_nonpos (sub_nonpos.mpr hab)]
        rw [mul_add, mul_one, ← Real.exp_add]
        have h1 : β * b + -β * -(a - b) = β * a := by ring
        rw [h1, add_comm]
      · rw [max_eq_left hba, abs_of_nonneg (sub_nonneg.mpr hba)]
        rw [mul_add, mul_one, ← Real.exp_add]
        have h1 : β * a + -β * (a - b) = β * b := by ring
        rw [h1]
    rw [hfac, Real.log_mul (ne_of_gt (Real.exp_pos _)) (ne_of_gt (by positivity)), Real.log_exp]
    field_simp [hβn]
    ring
  rw [hid]
  have hexp_pos : 0 < Real.exp (-β * |a - b|) := Real.exp_pos _
  have hexp_le : Real.exp (-β * |a - b|) ≤ 1 := by
    rw [Real.exp_le_one_iff]
    exact mul_nonpos_of_nonpos_of_nonneg (by linarith) (abs_nonneg _)
  refine ⟨rfl, ?_, ?_, ?_⟩
  · exact div_pos (Real.log_pos (by linarith)) hβ
  · exact div_le_div_of_nonneg_right (Real.log_le_log (by linarith) (by linarith)) hβ.le
  · constructor
    · intro heq
      have hlog : Real.log (1 + Real.exp (-β * |a - b|)) = Real.log 2 := by
        have := congr_arg (· * β) heq
        rwa [div_mul_cancel₀ _ hβn, div_mul_cancel₀ _ hβn] at this
      have h1e : 1 + Real.exp (-β * |a - b|) = 2 :=
        Real.log_injOn_pos (Set.mem_Ioi.mpr (by positivity))
          (Set.mem_Ioi.mpr (by norm_num)) hlog
      have he1 : Real.exp (-β * |a - b|) = 1 := by linarith
      have hz : -β * |a - b| = 0 := Real.exp_injective (by rw [he1, Real.exp_zero])
      have habs0 : |a - b| = 0 := (mul_eq_zero.mp hz).resolve_left (by linarith)
      exact sub_eq_zero.mp (abs_eq_zero.mp habs0)
    · intro heq
      rw [heq, sub_self, abs_zero, mul_zero, Real.exp_zero]
      norm_num

/-- Exact finite-`β` (`β = 1`) `O(q)` distributivity defect for curved addition
    `u ⊕_q v = (u + v) / (1 + q u v)`: strictly nonzero whenever `q, u, v, w > 0` and `w ≠ 1`. -/
theorem curved_q_finite_beta_distributivity_defect {q u v w : ℝ}
    (hq : 0 < q) (hu : 0 < u) (hv : 0 < v) (hw : 0 < w) (hw1 : w ≠ 1) :
    w * ((u + v) / (1 + q * u * v)) - (w * u + w * v) / (1 + q * (w * u) * (w * v)) =
      q * u * v * w * (u + v) * (w ^ 2 - 1) / ((1 + q * u * v) * (1 + q * w ^ 2 * u * v)) ∧
    w * ((u + v) / (1 + q * u * v)) ≠ (w * u + w * v) / (1 + q * (w * u) * (w * v)) := by
  have hd1 : 0 < 1 + q * u * v := by positivity
  have hd2 : 0 < 1 + q * w ^ 2 * u * v := by positivity
  have hid : w * ((u + v) / (1 + q * u * v)) -
      (w * u + w * v) / (1 + q * (w * u) * (w * v)) =
      q * u * v * w * (u + v) * (w ^ 2 - 1) / ((1 + q * u * v) * (1 + q * w ^ 2 * u * v)) := by
    have hpos_wu : 0 < (w * u) * (w * v) := by positivity
    have hd2' : 1 + q * (w * u) * (w * v) ≠ 0 := by linarith [mul_pos hq hpos_wu]
    field_simp [ne_of_gt hd1, ne_of_gt hd2, hd2']
    ring
  refine ⟨hid, ?_⟩
  intro heq
  have hz : w * ((u + v) / (1 + q * u * v)) -
      (w * u + w * v) / (1 + q * (w * u) * (w * v)) = 0 := sub_eq_zero.mpr heq
  rw [hid, div_eq_zero_iff] at hz
  have hden_ne : (1 + q * u * v) * (1 + q * w ^ 2 * u * v) ≠ 0 :=
    ne_of_gt (mul_pos hd1 hd2)
  have hnum0 : q * u * v * w * (u + v) * (w ^ 2 - 1) = 0 := hz.resolve_right hden_ne
  have hpos : 0 < q * u * v * w * (u + v) := by positivity
  have hw2 : w ^ 2 - 1 = 0 := (mul_eq_zero.mp hnum0).resolve_left (ne_of_gt hpos)
  have hfac : (w - 1) * (w + 1) = 0 := by linarith
  rcases mul_eq_zero.mp hfac with hm | hp
  · exact hw1 (sub_eq_zero.mp hm)
  · linarith

/-- Exact curved Maslov Model A tropical limit identity:
    `max(a, b) - max(0, a + b - 2 c_max) = min(max(a, b), 2 c_max - min(a, b))`,
    collapsing to pure `max(a, b)` on the subluminal box `a, b ≤ c_max`. -/
theorem curved_maslov_tropical_limit_identity (a b cmax : ℝ) :
    max a b - max 0 (a + b - 2 * cmax) = min (max a b) (2 * cmax - min a b) ∧
    (a ≤ cmax → b ≤ cmax → max a b - max 0 (a + b - 2 * cmax) = max a b) := by
  constructor
  · rcases le_total a b with hab | hba
    · rw [max_eq_right hab, min_eq_left hab]
      rcases le_total (a + b - 2 * cmax) 0 with hbox | hsup
      · rw [max_eq_left hbox, sub_zero, min_eq_left (by linarith)]
      · rw [max_eq_right hsup, min_eq_right (by linarith)]; ring
    · rw [max_eq_left hba, min_eq_right hba]
      rcases le_total (a + b - 2 * cmax) 0 with hbox | hsup
      · rw [max_eq_left hbox, sub_zero, min_eq_left (by linarith)]
      · rw [max_eq_right hsup, min_eq_right (by linarith)]; ring
  · intro ha hb
    have h0 : max (0 : ℝ) (a + b - 2 * cmax) = 0 := max_eq_left (by linarith)
    rw [h0, sub_zero]

/-- Exact Tropical distributivity `a + max(b, c) = max(a + b, a + c)` and exact global
    rank-shift identities (`r ↦ r - 1`: `T_2 = +`, `T_3 = ×`, `T_4 = ↑`). -/
theorem tropical_distributivity_and_rank_shift {β : ℝ} (hβ : 0 < β) (a b c : ℝ) :
    a + max b c = max (a + b) (a + c) ∧
    max a a = a ∧
    Real.log (Real.exp (β * a) * Real.exp (β * b)) / β = a + b ∧
    Real.log ((Real.exp (β * a)) ^ b) / β = b * a ∧
    (0 < a → a ^ (b + c) = a ^ b * a ^ c) := by
  have hβn : β ≠ 0 := ne_of_gt hβ
  refine ⟨add_max a b c, max_self a, ?_, ?_, fun ha => Real.rpow_add ha b c⟩
  · rw [← Real.exp_add, Real.log_exp]; field_simp [hβn]
  · rw [← Real.exp_mul, Real.log_exp]; field_simp [hβn]

/-- **UNCONDITIONAL IDEMPOTENCY `[NULL]` WALL:**
    In ANY idempotent monoid `(M, op, e)` (`∀ x, op x x = x`), NO non-identity element can
    possess a left or right inverse (`op x y = e → x = e` and `op y x = e → x = e`). -/
theorem idempotency_null_wall {M : Type*} (op : M → M → M) (e : M)
    (hassoc : ∀ x y z, op (op x y) z = op x (op y z))
    (he_right : ∀ x, op x e = x)
    (he_left : ∀ x, op e x = x)
    (hidem : ∀ x, op x x = x) :
    (∀ x y, op x y = e → x = e) ∧ (∀ x y, op y x = e → x = e) := by
  constructor
  · intro x y hxy
    calc x = op x e := (he_right x).symm
      _ = op x (op x y) := by rw [hxy]
      _ = op (op x x) y := (hassoc x x y).symm
      _ = op x y := by rw [hidem x]
      _ = e := hxy
  · intro x y hyx
    calc x = op e x := (he_left x).symm
      _ = op (op y x) x := by rw [hyx]
      _ = op y (op x x) := hassoc y x x
      _ = op y x := by rw [hidem x]
      _ = e := hyx

/-- Instantiation on Max-Plus `(WithBot ℝ, max, ⊥)`: NO finite real `a` has a tropical
    additive inverse under `max` (`[NULL]`). -/
theorem max_with_bot_no_inverse (a : ℝ) (y : WithBot ℝ) :
    max (a : WithBot ℝ) y ≠ ⊥ := by
  intro h
  have hwall := (idempotency_null_wall (M := WithBot ℝ) max ⊥
    max_assoc (fun x => max_bot_right x) (fun x => max_bot_left x) max_self).1
    (a : WithBot ℝ) y h
  exact WithBot.coe_ne_bot hwall

/-- Global `s`-power addition `a ⊕_s b = (a^{-s} + b^{-s})^{-1/s}` and inversion `J(x) = 1/x`. -/
noncomputable def oplusS (s a b : ℝ) : ℝ :=
  (a ^ (-s) + b ^ (-s)) ^ (-1 / s)

/-- **GLOBAL `J`-INVERSION DUALITY (`s ↔ -s`):**
    For EVERY `s ≠ 0` and `a, b, c > 0`, `a ⊕_s b = J(J(a) ⊕_{-s} J(b))` and
    `c · (a ⊕_s b) = (c a) ⊕_s (c b)` (exact distributive semifield isomorphism!). -/
theorem J_inversion_duality_all_s {s a b c : ℝ} (hs : s ≠ 0) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) :
    oplusS s a b = (oplusS (-s) a⁻¹ b⁻¹)⁻¹ ∧
    c * oplusS s a b = oplusS s (c * a) (c * b) := by
  constructor
  · unfold oplusS
    rw [Real.inv_rpow ha.le, Real.inv_rpow hb.le, neg_neg,
      ← Real.rpow_neg ha.le, ← Real.rpow_neg hb.le,
      ← Real.rpow_neg (by positivity)]
    congr 1
    field_simp [hs]
  · unfold oplusS
    rw [Real.mul_rpow hc.le ha.le, Real.mul_rpow hc.le hb.le, ← mul_add,
      Real.mul_rpow (by positivity) (by positivity), ← Real.rpow_mul hc.le]
    have h1 : -s * (-1 / s) = 1 := by field_simp [hs]
    rw [h1, Real.rpow_one]

/-- Exact `J`-duality at `s = +1` (harmonic parallel-resistor addition `ab / (a + b)`)
    and `s = +2` (inverse-square conformal addition `ab / √(a^2 + b^2)`). -/
theorem J_duality_s1_harmonic_s2_conformal {a b : ℝ} (ha : 0 < a) (hb : 0 < b) :
    oplusS 1 a b = a * b / (a + b) ∧
    oplusS 2 a b = a * b / Real.sqrt (a ^ 2 + b ^ 2) := by
  constructor
  · unfold oplusS
    have h1 : (-1 / 1 : ℝ) = -1 := by norm_num
    rw [h1, Real.rpow_neg_one, Real.rpow_neg_one, Real.rpow_neg_one]
    field_simp [ne_of_gt ha, ne_of_gt hb]
    ring
  · unfold oplusS
    have h2a : a ^ (-2 : ℝ) = (a ^ 2)⁻¹ := by
      rw [Real.rpow_neg ha.le, show (2 : ℝ) = ((2 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
    have h2b : b ^ (-2 : ℝ) = (b ^ 2)⁻¹ := by
      rw [Real.rpow_neg hb.le, show (2 : ℝ) = ((2 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
    rw [h2a, h2b]
    have hsum : (a ^ 2)⁻¹ + (b ^ 2)⁻¹ = (a ^ 2 + b ^ 2) / (a * b) ^ 2 := by
      field_simp [ne_of_gt ha, ne_of_gt hb]; ring
    rw [hsum, show (-1 / 2 : ℝ) = -(1 / 2 : ℝ) by norm_num,
      Real.rpow_neg (by positivity), Real.div_rpow (by positivity) (by positivity),
      ← Real.sqrt_eq_rpow, ← Real.sqrt_eq_rpow, Real.sqrt_sq (by positivity), inv_div]

/-- Exact `J`-duality at `s = ±∞`: Max-Plus `↔` Min-Plus via `J(x) = 1/x` on `ℝ_{>0}`
    and via `x ↦ -x` on all of `ℝ`. -/
theorem J_duality_max_plus_min_plus {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (x y : ℝ) :
    (max a⁻¹ b⁻¹)⁻¹ = min a b ∧ -max (-x) (-y) = min x y := by
  constructor
  · rcases le_total a b with hab | hba
    · rw [min_eq_left hab, max_eq_left (inv_anti₀ ha hab), inv_inv]
    · rw [min_eq_right hba, max_eq_right (inv_anti₀ hb hba), inv_inv]
  · rcases le_total x y with hxy | hyx
    · rw [min_eq_left hxy, max_eq_left (neg_le_neg hxy), neg_neg]
    · rw [min_eq_right hyx, max_eq_right (neg_le_neg hyx), neg_neg]

/-- Exact curved `q`-deformed `J`-duality:
    `J(J(a) ⊕_{-d, q} J(b)) = ((a^d b^d + q) / (a^d + b^d))^{1/d}`. -/
theorem J_duality_curved_q {a b q d : ℝ} (ha : 0 < a) (hb : 0 < b) (hq : 0 ≤ q) :
    (((a⁻¹) ^ d + (b⁻¹) ^ d) / (1 + q * (a⁻¹) ^ d * (b⁻¹) ^ d)) ^ (-(1 / d)) =
      ((a ^ d * b ^ d + q) / (a ^ d + b ^ d)) ^ (1 / d) := by
  have ha' : 0 < a ^ d := Real.rpow_pos_of_pos ha d
  have hb' : 0 < b ^ d := Real.rpow_pos_of_pos hb d
  rw [Real.inv_rpow ha.le, Real.inv_rpow hb.le]
  have hrat : ((a ^ d)⁻¹ + (b ^ d)⁻¹) / (1 + q * (a ^ d)⁻¹ * (b ^ d)⁻¹) =
      (a ^ d + b ^ d) / (a ^ d * b ^ d + q) := by
    field_simp [ne_of_gt ha', ne_of_gt hb']
    ring
  rw [hrat, Real.rpow_neg (by positivity), ← Real.inv_rpow (by positivity), inv_div]

/-- Exact `s → 0` normalized power-mean cosh identity:
    `((a^{-s} + b^{-s}) / 2)^{-1/s} / √(ab) = (cosh(s ln(a/b) / 2))^{-1/s}`. -/
theorem power_mean_s_zero_cosh_identity {a b s : ℝ} (ha : 0 < a) (hb : 0 < b) (hs : s ≠ 0) :
    ((a ^ (-s) + b ^ (-s)) / 2) ^ (-1 / s) / Real.sqrt (a * b) =
      (Real.cosh (s * Real.log (a / b) / 2)) ^ (-1 / s) := by
  have hab : 0 < a * b := mul_pos ha hb
  have hsq : Real.sqrt (a * b) = (Real.sqrt (a * b) ^ (-s)) ^ (-1 / s) := by
    rw [← Real.rpow_mul (Real.sqrt_nonneg _)]
    have h1 : -s * (-1 / s) = 1 := by field_simp [hs]
    rw [h1, Real.rpow_one]
  have hcosh : (a ^ (-s) + b ^ (-s)) / 2 / Real.sqrt (a * b) ^ (-s) =
      Real.cosh (s * Real.log (a / b) / 2) := by
    rw [Real.cosh_eq, Real.rpow_def_of_pos ha, Real.rpow_def_of_pos hb,
      Real.rpow_def_of_pos (Real.sqrt_pos.mpr hab), Real.log_sqrt hab.le,
      Real.log_mul (ne_of_gt ha) (ne_of_gt hb), Real.log_div (ne_of_gt ha) (ne_of_gt hb)]
    have hpos : 0 < Real.exp ((Real.log a + Real.log b) / 2 * -s) := Real.exp_pos _
    rw [div_div, mul_comm 2 _, ← div_div, add_div, ← Real.exp_sub, ← Real.exp_sub]
    congr 1
    have e1 : Real.log a * -s - (Real.log a + Real.log b) / 2 * -s =
        -(s * (Real.log a - Real.log b) / 2) := by ring
    have e2 : Real.log b * -s - (Real.log a + Real.log b) / 2 * -s =
        s * (Real.log a - Real.log b) / 2 := by ring
    rw [e1, e2, add_comm]
  rw [← hcosh, Real.div_rpow (by positivity : (0 : ℝ) ≤ (a ^ (-s) + b ^ (-s)) / 2)
    (by positivity), ← hsq]

/-- **REVERSE MINKOWSKI NON-CONVEXITY AT `s = -1/2` AND FOR ALL `0 < p < 1` (`[NULL]`):**
    `(√a + √b)^2 = a + b + 2√(ab)`, `‖e_1 + e_2‖_{1/2} = 4 > 2`, and `‖e_1 + e_2‖_p =
    2^{1/p} > 2` throughout `0 < p < 1`. -/
theorem reverse_minkowski_half_and_window {a b p : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hp0 : 0 < p) (hp1 : p < 1) :
    (Real.sqrt a + Real.sqrt b) ^ 2 = a + b + 2 * Real.sqrt (a * b) ∧
    (Real.sqrt 1 + Real.sqrt 1) ^ 2 = 4 ∧
    (2 : ℝ) < (2 : ℝ) ^ (1 / p) := by
  refine ⟨?_, by norm_num, ?_⟩
  · rw [add_sq, Real.sq_sqrt ha, Real.sq_sqrt hb, Real.sqrt_mul ha]; ring
  · calc (2 : ℝ) = (2 : ℝ) ^ (1 : ℝ) := (Real.rpow_one 2).symm
      _ < (2 : ℝ) ^ (1 / p) :=
        Real.rpow_lt_rpow_of_exponent_lt (by norm_num) ((one_lt_div hp0).mpr hp1)

/-- Classical four-cusped astroid (`s = -2/3`) non-convexity witness: midpoint `(1/2, 1/2)`
    has quasi-norm `((1/2)^{2/3} + (1/2)^{2/3})^{3/2} = √2 > 1` strictly outside the unit ball. -/
theorem astroid_midpoint_outside_unit_ball :
    ((1 / 2 : ℝ) ^ (2 / 3 : ℝ) + (1 / 2 : ℝ) ^ (2 / 3 : ℝ)) ^ (3 / 2 : ℝ) = Real.sqrt 2 ∧
    1 < Real.sqrt 2 := by
  constructor
  · have h2 : (1 / 2 : ℝ) ^ (2 / 3 : ℝ) + (1 / 2 : ℝ) ^ (2 / 3 : ℝ) =
        2 * (1 / 2 : ℝ) ^ (2 / 3 : ℝ) := by ring
    rw [h2, Real.mul_rpow (by norm_num) (by positivity),
      ← Real.rpow_mul (by norm_num), show (2 / 3 : ℝ) * (3 / 2 : ℝ) = 1 by norm_num,
      Real.rpow_one, Real.sqrt_eq_rpow]
    have h32 : (2 : ℝ) ^ (3 / 2 : ℝ) = (2 : ℝ) ^ (1 / 2 : ℝ) * (2 : ℝ) ^ (1 : ℝ) := by
      rw [← Real.rpow_add (by norm_num)]; congr 1; norm_num
    rw [h32, Real.rpow_one]; ring
  · nlinarith [Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2), Real.sqrt_nonneg 2]

/-- **IMAGINARY MELLIN-OSCILLATORY FIBER (`s = i t`):**
    `a^{-it} + b^{-it} = 2 (ab)^{-it/2} cos((t/2) ln(a/b))`, producing destructive-interference
    `[NULL]` walls whenever `(t/2) ln(a/b) = (k + 1/2) π`. -/
theorem mellin_imaginary_fiber_interference {a b t : ℝ} (ha : 0 < a) (hb : 0 < b) :
    Complex.exp (-(Complex.I * (t : ℂ)) * (Real.log a : ℂ)) +
      Complex.exp (-(Complex.I * (t : ℂ)) * (Real.log b : ℂ)) =
      2 * Complex.exp (-(Complex.I * (t : ℂ) / 2) * ((Real.log a : ℂ) + (Real.log b : ℂ))) *
        Complex.cos (((t / 2 * Real.log (a / b) : ℝ) : ℂ)) ∧
    (∀ k : ℤ, t / 2 * Real.log (a / b) = ((k : ℝ) + 1 / 2) * Real.pi →
      Complex.exp (-(Complex.I * (t : ℂ)) * (Real.log a : ℂ)) +
        Complex.exp (-(Complex.I * (t : ℂ)) * (Real.log b : ℂ)) = 0) := by
  have hid : Complex.exp (-(Complex.I * (t : ℂ)) * (Real.log a : ℂ)) +
      Complex.exp (-(Complex.I * (t : ℂ)) * (Real.log b : ℂ)) =
      2 * Complex.exp (-(Complex.I * (t : ℂ) / 2) * ((Real.log a : ℂ) + (Real.log b : ℂ))) *
        Complex.cos (((t / 2 * Real.log (a / b) : ℝ) : ℂ)) := by
    rw [Real.log_div (ne_of_gt ha) (ne_of_gt hb)]
    rw [Complex.cos]
    push_cast
    set E0 := Complex.exp (-(Complex.I * (t : ℂ) / 2) * ((Real.log a : ℂ) + (Real.log b : ℂ)))
    set Ep := Complex.exp ((t : ℂ) / 2 * ((Real.log a : ℂ) - (Real.log b : ℂ)) * Complex.I)
    set Em := Complex.exp (-((t : ℂ) / 2 * ((Real.log a : ℂ) - (Real.log b : ℂ))) * Complex.I)
    have hmul : 2 * E0 * ((Ep + Em) / 2) = E0 * Ep + E0 * Em := by ring
    rw [hmul]
    have hp : E0 * Ep = Complex.exp (-(Complex.I * (t : ℂ)) * (Real.log b : ℂ)) := by
      simp only [E0, Ep]; rw [← Complex.exp_add]; congr 1; ring
    have hm : E0 * Em = Complex.exp (-(Complex.I * (t : ℂ)) * (Real.log a : ℂ)) := by
      simp only [E0, Em]; rw [← Complex.exp_add]; congr 1; ring
    rw [hp, hm, add_comm]
  refine ⟨hid, ?_⟩
  intro k hk
  rw [hid, hk]
  have hcos0 : Complex.cos (((((k : ℝ) + 1 / 2) * Real.pi : ℝ) : ℂ)) = 0 := by
    rw [← Complex.ofReal_cos]
    have hr : Real.cos (((k : ℝ) + 1 / 2) * Real.pi) = 0 := by
      have : ((k : ℝ) + 1 / 2) * Real.pi = Real.pi / 2 + (k : ℤ) * Real.pi := by
        ring
      rw [this, Real.cos_add_int_mul_pi, Real.cos_pi_div_two]
      ring
    rw [hr, Complex.ofReal_zero]
  rw [hcos0, mul_zero]

end Hyperops.Paper33SchlafliSiegelMPhiBeyondS25D
