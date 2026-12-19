/-
# Quintic Inverses on the 5D Construction: Bring–Jerrard Reduction, 2-Torsion Walls,
  All-Order Iterated Antiderivative Tower, and Galois / Indecomposability Backbone

Machine-checked formalization of core theorems from `theorems/quintic_inverses_5d.md`:
1. **Bring–Jerrard Deformed Generator Equivalence** (Thm. I.1):
   Strict monotonicity and injectivity of `phi5 q x = (1 - q) * x + q * x ^ 5` and
   `bringPoly y = y ^ 5 + y`, plus the exact rescaling bijection between `phi5 q x = t`
   and `bringPoly y = (q ^ (1/4) / (1 - q) ^ (5/4)) * t` and its inverse form.
2. **Exact 5D Strip-1 Rank-Level-Set Inversion** (Thm. I.2):
   Characterization of `F1 q t = F1 q a + F1 q b` via `rankLevelSet a b t` and exact
   boundary values `rankLevelSet a b (a + b) = 1`, `rankLevelSet a b (a * b) = 2`.
3. **2-Torsion Wall Discriminant Identity** (Thm. II.1):
   Exact discriminant identity `A ^ 2 - 16 = (3125 * t ^ 4 - 256) / 16` for
   `A = (25 * √5 / 4) * t ^ 2`, exact branch-point threshold `|t| = 4 / 5 ^ (5/4)`,
   and the `s = k - k⁻¹` quadratic equivalence `s ^ 2 + A * s + 4 = 0`.
4. **All-Order Pure-Polynomial Iterated Antiderivative Tower `I^m[BR](z)`** (Thm. IV.2):
   Exact two-term rational recurrence `cBR`, polynomial tower `polyBR m : Polynomial ℚ`,
   all-order derivative identity `(polyBR (m + 1)).derivative = polyBR m * (1 + 5 * X ^ 4)`,
   real-analytic `HasDerivAt` corollary along any smooth branch of `y ^ 5 + y = z`,
   and explicit degree-≤ 4 reductions for `m = 1` and `m = 2`.
5. **Group-Theoretic Orders & Indecomposability Backbone** (Thms. III.1–III.2):
   Exact finite-group cardinalities `|GL₂(𝔽₅)| = 480`, `|SL₂(𝔽₅)| = 120`, `|S₅| = 120`,
   `|A₅| = 60` (matching `|PGL₂(𝔽₅)| = 480 / 4 = |S₅|` and `|PSL₂(𝔽₅)| = 120 / 2 = |A₅|`),
   and universal polynomial indecomposability of `X ^ n + X` over any field of
   characteristic `0` for every `n ≥ 2`.
-/
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.Monotone
import Mathlib.Algebra.Polynomial.Derivative
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.Data.ZMod.Basic
import Mathlib.Algebra.Field.ZMod
import Mathlib.LinearAlgebra.Matrix.GeneralLinearGroup.Defs
import Mathlib.LinearAlgebra.Matrix.SpecialLinearGroup
import Mathlib.GroupTheory.Perm.Fin
import Mathlib.GroupTheory.SpecificGroups.Alternating

namespace Hyperops.Groups.Quintic5D

open Real Polynomial

/-! ## Part 1: Bring–Jerrard Deformed Generator Equivalence (Thm. I.1) -/

/-- The degree-5 deformed polynomial generator `Φ^{(5)}_q(x) = (1 - q) x + q x^5`. -/
def phi5 (q x : ℝ) : ℝ := (1 - q) * x + q * x ^ 5

/-- The Bring–Jerrard polynomial `y ↦ y^5 + y`. -/
def bringPoly (y : ℝ) : ℝ := y ^ 5 + y

/-- Exact derivative of the deformed quintic generator `phi5 q`. -/
theorem hasDerivAt_phi5 (q x : ℝ) :
    HasDerivAt (phi5 q) ((1 - q) + 5 * q * x ^ 4) x := by
  have h1 : HasDerivAt (fun t : ℝ => (1 - q) * t) (1 - q) x := by
    simpa using (hasDerivAt_id x).const_mul (1 - q)
  have h2 : HasDerivAt (fun t : ℝ => q * t ^ 5) (5 * q * x ^ 4) x := by
    have hp : HasDerivAt (fun t : ℝ => t ^ 5) (5 * x ^ 4) x := by
      simpa using (hasDerivAt_pow 5 x)
    exact (hp.const_mul q).congr_deriv (by ring)
  exact h1.add h2

/-- Strict positivity of the derivative of `phi5 q` for `q ∈ (0, 1)`. -/
theorem phi5_deriv_pos {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (x : ℝ) :
    0 < (1 - q) + 5 * q * x ^ 4 := by
  have hx4 : 0 ≤ x ^ 4 := by positivity
  have h1q : 0 < 1 - q := sub_pos.mpr hq1
  nlinarith

/-- For every `q ∈ (0, 1)`, `phi5 q` is strictly increasing on `ℝ`. -/
theorem strictMono_phi5 {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) :
    StrictMono (phi5 q) := by
  refine strictMono_of_deriv_pos fun x => ?_
  rw [(hasDerivAt_phi5 q x).deriv]
  exact phi5_deriv_pos hq0 hq1 x

/-- For every `q ∈ (0, 1)`, `phi5 q` is injective on `ℝ`. -/
theorem phi5_injective {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) :
    Function.Injective (phi5 q) :=
  (strictMono_phi5 hq0 hq1).injective

/-- Exact derivative of the Bring–Jerrard polynomial `bringPoly`. -/
theorem hasDerivAt_bringPoly (y : ℝ) :
    HasDerivAt bringPoly (5 * y ^ 4 + 1) y := by
  have hp : HasDerivAt (fun t : ℝ => t ^ 5) (5 * y ^ 4) y := by
    simpa using (hasDerivAt_pow 5 y)
  exact hp.add (hasDerivAt_id y)

/-- The Bring–Jerrard polynomial `y ↦ y^5 + y` is strictly increasing on `ℝ`. -/
theorem strictMono_bringPoly : StrictMono bringPoly := by
  refine strictMono_of_deriv_pos fun y => ?_
  rw [(hasDerivAt_bringPoly y).deriv]
  have hy4 : 0 ≤ y ^ 4 := by positivity
  linarith

/-- The Bring–Jerrard polynomial `y ↦ y^5 + y` is injective on `ℝ`. -/
theorem bringPoly_injective : Function.Injective bringPoly :=
  strictMono_bringPoly.injective

/-- Algebraic rescaling identity linking `bringPoly` and `phi5 q` for `q ∈ (0, 1)`. -/
theorem bringPoly_rescale_eq_phi5 {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (x : ℝ) :
    bringPoly ((q / (1 - q)) ^ ((1 : ℝ) / 4) * x) =
      (q ^ ((1 : ℝ) / 4) / (1 - q) ^ ((5 : ℝ) / 4)) * phi5 q x := by
  have h1q : 0 < 1 - q := sub_pos.mpr hq1
  have hr : 0 < q / (1 - q) := div_pos hq0 h1q
  set c : ℝ := (q / (1 - q)) ^ ((1 : ℝ) / 4)
  have hc_pow4 : c ^ 4 = q / (1 - q) := by
    change ((q / (1 - q)) ^ ((1 : ℝ) / 4)) ^ (4 : ℕ) = q / (1 - q)
    rw [← Real.rpow_natCast, ← Real.rpow_mul hr.le]
    norm_num
  have hc_div : c / (1 - q) = q ^ ((1 : ℝ) / 4) / (1 - q) ^ ((5 : ℝ) / 4) := by
    have hsplit : c = q ^ ((1 : ℝ) / 4) / (1 - q) ^ ((1 : ℝ) / 4) :=
      Real.div_rpow hq0.le h1q.le ((1 : ℝ) / 4)
    have h54 : (1 - q) ^ ((1 : ℝ) / 4) * (1 - q) = (1 - q) ^ ((5 : ℝ) / 4) := by
      conv_lhs => rhs; rw [← Real.rpow_one (1 - q)]
      rw [← Real.rpow_add h1q]
      norm_num
    rw [hsplit, div_div, h54]
  have h5 : (c * x) ^ 5 = c * (q / (1 - q)) * x ^ 5 := by
    calc (c * x) ^ 5 = c * c ^ 4 * x ^ 5 := by ring
      _ = c * (q / (1 - q)) * x ^ 5 := by rw [hc_pow4]
  simp only [bringPoly, phi5]
  rw [h5, ← hc_div]
  field_simp [h1q.ne']
  ring

/-- **Theorem I.1 (Exact Bring–Jerrard Deformed Generator Equivalence):**
For every `q ∈ (0, 1)` and `x, t ∈ ℝ`, solving `phi5 q x = t` is equivalent to solving
`y ^ 5 + y = (q ^ (1/4) / (1 - q) ^ (5/4)) * t` with `y = (q / (1 - q)) ^ (1/4) * x`. -/
theorem phi5_eq_iff_bringPoly {q x t : ℝ} (hq0 : 0 < q) (hq1 : q < 1) :
    phi5 q x = t ↔
      (let y := (q / (1 - q)) ^ ((1 : ℝ) / 4) * x
       y ^ 5 + y = (q ^ ((1 : ℝ) / 4) / (1 - q) ^ ((5 : ℝ) / 4)) * t) := by
  have h1q : 0 < 1 - q := sub_pos.mpr hq1
  have hfac_pos : 0 < q ^ ((1 : ℝ) / 4) / (1 - q) ^ ((5 : ℝ) / 4) :=
    div_pos (Real.rpow_pos_of_pos hq0 _) (Real.rpow_pos_of_pos h1q _)
  dsimp only
  change phi5 q x = t ↔
    bringPoly ((q / (1 - q)) ^ ((1 : ℝ) / 4) * x) =
      (q ^ ((1 : ℝ) / 4) / (1 - q) ^ ((5 : ℝ) / 4)) * t
  rw [bringPoly_rescale_eq_phi5 hq0 hq1 x]
  exact (mul_right_inj' hfac_pos.ne').symm

/-- **Theorem I.1 (Inverse Form):**
If `y ^ 5 + y = (q ^ (1/4) / (1 - q) ^ (5/4)) * t`, then `x = ((1 - q) / q) ^ (1/4) * y`
solves `phi5 q x = t`. -/
theorem phi5_of_bringPoly_eq {q y t : ℝ} (hq0 : 0 < q) (hq1 : q < 1)
    (hy : y ^ 5 + y = (q ^ ((1 : ℝ) / 4) / (1 - q) ^ ((5 : ℝ) / 4)) * t) :
    phi5 q (((1 - q) / q) ^ ((1 : ℝ) / 4) * y) = t := by
  have h1q : 0 < 1 - q := sub_pos.mpr hq1
  rw [phi5_eq_iff_bringPoly hq0 hq1]
  dsimp only
  have hcancel :
      (q / (1 - q)) ^ ((1 : ℝ) / 4) * (((1 - q) / q) ^ ((1 : ℝ) / 4) * y) = y := by
    rw [← mul_assoc, ← Real.mul_rpow (div_nonneg hq0.le h1q.le) (div_nonneg h1q.le hq0.le)]
    have h1 : (q / (1 - q)) * ((1 - q) / q) = 1 := by field_simp [hq0.ne', h1q.ne']
    rw [h1, Real.one_rpow, one_mul]
  rw [hcancel]
  exact hy

/-- Midpoint specialization `q = 1/2`: `phi5 (1/2) x = t ↔ x ^ 5 + x = 2 * t`. -/
theorem phi5_half_eq_iff (x t : ℝ) :
    phi5 (1 / 2) x = t ↔ x ^ 5 + x = 2 * t := by
  unfold phi5
  constructor <;> intro h <;> linarith

/-! ## Part 2: Exact 5D Strip-1 Rank-Level-Set Inversion (Thm. I.2) -/

/-- The Strip-1 Construction A generator `F_{1,q}(x) = (1 - q) x + q log x`. -/
noncomputable def F1 (q x : ℝ) : ℝ := (1 - q) * x + q * Real.log x

/-- The 5D Strip-1 rank level-set coordinate
`r_t(a, b) = 1 + (a + b - t) / ((a + b - t) + log (t / (a * b)))`. -/
noncomputable def rankLevelSet (a b t : ℝ) : ℝ :=
  1 + (a + b - t) / ((a + b - t) + Real.log (t / (a * b)))

/-- Exact algebraic equivalence characterizing `F1 q t = F1 q a + F1 q b` via `rankLevelSet`. -/
theorem F1_eq_add_iff_rankLevelSet {a b t q : ℝ}
    (ha : 0 < a) (hb : 0 < b) (ht : 0 < t)
    (hden : (a + b - t) + Real.log (t / (a * b)) ≠ 0) :
    F1 q t = F1 q a + F1 q b ↔ q = rankLevelSet a b t - 1 := by
  have hab : 0 < a * b := mul_pos ha hb
  have hlog : Real.log (t / (a * b)) = Real.log t - (Real.log a + Real.log b) := by
    rw [Real.log_div ht.ne' hab.ne', Real.log_mul ha.ne' hb.ne']
  have hdiff :
      F1 q t - (F1 q a + F1 q b) =
        q * ((a + b - t) + Real.log (t / (a * b))) - (a + b - t) := by
    unfold F1
    rw [hlog]
    ring
  rw [← sub_eq_zero, hdiff, sub_eq_zero, rankLevelSet, add_sub_cancel_left]
  constructor
  · intro h
    exact eq_div_of_mul_eq hden h
  · intro h
    rw [h, div_mul_cancel₀ _ hden]

/-- **Theorem I.2 (5D Strip-1 Rank-Level-Set Inversion):**
For all `a, b, t > 0` with nonvanishing denominator `(a + b - t) + log (t / (a * b)) ≠ 0`,
letting `q = rankLevelSet a b t - 1` solves `F1 q t = F1 q a + F1 q b`. -/
theorem F1_rankLevelSet {a b t : ℝ}
    (ha : 0 < a) (hb : 0 < b) (ht : 0 < t)
    (hden : (a + b - t) + Real.log (t / (a * b)) ≠ 0) :
    F1 (rankLevelSet a b t - 1) t =
      F1 (rankLevelSet a b t - 1) a + F1 (rankLevelSet a b t - 1) b :=
  (F1_eq_add_iff_rankLevelSet ha hb ht hden).mpr rfl

/-- Endpoint at addition (`t = a + b`): `rankLevelSet a b (a + b) = 1`. -/
theorem rankLevelSet_add (a b : ℝ) :
    rankLevelSet a b (a + b) = 1 := by
  unfold rankLevelSet
  simp

/-- Nonvanishing of the rank-level-set denominator at `t = a + b` when `a + b ≠ a * b`. -/
theorem rankLevelSet_add_denom_ne_zero {a b : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hab : a + b ≠ a * b) :
    (a + b - (a + b)) + Real.log ((a + b) / (a * b)) ≠ 0 := by
  have hpos : 0 < (a + b) / (a * b) := div_pos (add_pos ha hb) (mul_pos ha hb)
  have hne1 : (a + b) / (a * b) ≠ 1 := by
    intro h
    apply hab
    exact (div_eq_one_iff_eq (mul_pos ha hb).ne').mp h
  rw [sub_self, zero_add]
  intro hlog
  rcases Real.log_eq_zero.mp hlog with h0 | h1 | hm1
  · exact hpos.ne' h0
  · exact hne1 h1
  · linarith

/-- Endpoint at multiplication (`t = a * b`, `a, b > 0`, `a + b ≠ a * b`):
`rankLevelSet a b (a * b) = 2`. -/
theorem rankLevelSet_mul {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (hab : a + b ≠ a * b) :
    rankLevelSet a b (a * b) = 2 := by
  have hmul : a * b ≠ 0 := (mul_pos ha hb).ne'
  have hsub : a + b - a * b ≠ 0 := sub_ne_zero.mpr hab
  unfold rankLevelSet
  rw [div_self hmul, Real.log_one, add_zero, div_self hsub]
  norm_num

/-! ## Part 3: 2-Torsion Wall Discriminant Identity (Thm. II.1) -/

/-- The 2-torsion wall modular parameter `A(t) = (5^(5/2) / 4) * t^2 = (25 * √5 / 4) * t^2`. -/
noncomputable def wallParam (t : ℝ) : ℝ := (25 * Real.sqrt 5 / 4) * t ^ 2

/-- Compatibility of `25 * √5` with `5 ^ (5/2)`. -/
theorem twentyfive_sqrt_five_eq_rpow :
    (25 : ℝ) * Real.sqrt 5 = (5 : ℝ) ^ ((5 : ℝ) / 2) := by
  have h5 : (0 : ℝ) ≤ 5 := by norm_num
  have hsq : ((5 : ℝ) ^ ((5 : ℝ) / 2)) ^ (2 : ℕ) = ((25 : ℝ) * Real.sqrt 5) ^ (2 : ℕ) := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul h5]
    have hmul : ((5 : ℝ) / 2) * (2 : ℕ) = (5 : ℕ) := by norm_num
    rw [hmul, Real.rpow_natCast]
    ring_nf
    rw [Real.sq_sqrt h5]
    norm_num
  have hpos1 : 0 ≤ (5 : ℝ) ^ ((5 : ℝ) / 2) := Real.rpow_nonneg h5 _
  have hpos2 : 0 ≤ (25 : ℝ) * Real.sqrt 5 := by positivity
  exact (pow_left_inj₀ hpos2 hpos1 (by norm_num : (2 : ℕ) ≠ 0)).mp hsq.symm

/-- **Theorem II.1 (2-Torsion Wall Discriminant Identity):**
With `A = (25 * √5 / 4) * t ^ 2`, the quadratic discriminant `A ^ 2 - 16` equals
`(3125 * t ^ 4 - 256) / 16`. -/
theorem wallParam_sq_sub_sixteen (t : ℝ) :
    (wallParam t) ^ 2 - 16 = (3125 * t ^ 4 - 256) / 16 := by
  unfold wallParam
  have hsq : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  calc ((25 * Real.sqrt 5 / 4) * t ^ 2) ^ 2 - 16
      = (625 * (Real.sqrt 5 ^ 2) * t ^ 4) / 16 - 16 := by ring
    _ = (625 * 5 * t ^ 4) / 16 - 16 := by rw [hsq]
    _ = (3125 * t ^ 4 - 256) / 16 := by ring

/-- Exact quartic form of the quintic branch-point threshold. -/
theorem quintic_discriminant_eq_zero_iff_pow4 (t : ℝ) :
    3125 * t ^ 4 - 256 = 0 ↔ t ^ 4 = 256 / 3125 := by
  constructor <;> intro h <;> linarith

/-- **Theorem II.1 (Quintic Branch-Point Threshold):**
`3125 * t ^ 4 - 256 = 0 ↔ |t| = 4 / 5 ^ (5/4)`. -/
theorem quintic_discriminant_eq_zero_iff_abs (t : ℝ) :
    3125 * t ^ 4 - 256 = 0 ↔ |t| = 4 / (5 : ℝ) ^ ((5 : ℝ) / 4) := by
  have h5 : (0 : ℝ) ≤ 5 := by norm_num
  have hpow4 : ((5 : ℝ) ^ ((5 : ℝ) / 4)) ^ (4 : ℕ) = 3125 := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul h5]
    have hmul : ((5 : ℝ) / 4) * (4 : ℕ) = (5 : ℕ) := by norm_num
    rw [hmul, Real.rpow_natCast]
    norm_num
  have hrhs_nonneg : 0 ≤ 4 / (5 : ℝ) ^ ((5 : ℝ) / 4) := by positivity
  have habs4 : |t| ^ 4 = t ^ 4 := by
    calc |t| ^ 4 = (|t| ^ 2) ^ 2 := by ring
      _ = (t ^ 2) ^ 2 := by rw [sq_abs]
      _ = t ^ 4 := by ring
  rw [quintic_discriminant_eq_zero_iff_pow4]
  constructor
  · intro ht
    refine (pow_left_inj₀ (abs_nonneg t) hrhs_nonneg (by norm_num : (4 : ℕ) ≠ 0)).mp ?_
    rw [habs4, div_pow, hpow4, ht]
    norm_num
  · intro habs
    have h4 : |t| ^ 4 = (4 / (5 : ℝ) ^ ((5 : ℝ) / 4)) ^ 4 := congrArg (· ^ 4) habs
    rw [habs4, div_pow, hpow4] at h4
    simpa [show (4 : ℝ) ^ 4 = 256 by norm_num] using h4

/-- **Theorem II.1 (`s = k - k⁻¹` Quadratic Equivalence):**
For every nonzero `k` in any field `K`,
`(k - k⁻¹)^2 + A (k - k⁻¹) + 4 = 0 ↔ k^4 + A k^3 + 2 k^2 - A k + 1 = 0`. -/
theorem torsionWall_quadratic_iff {K : Type*} [Field K] {A k : K} (hk : k ≠ 0) :
    (k - k⁻¹) ^ 2 + A * (k - k⁻¹) + 4 = 0 ↔
      k ^ 4 + A * k ^ 3 + 2 * k ^ 2 - A * k + 1 = 0 := by
  have hk2 : k ^ 2 ≠ 0 := pow_ne_zero 2 hk
  have hid :
      k ^ 2 * ((k - k⁻¹) ^ 2 + A * (k - k⁻¹) + 4) =
        k ^ 4 + A * k ^ 3 + 2 * k ^ 2 - A * k + 1 := by
    field_simp [hk]
    ring
  rw [← hid, mul_eq_zero]
  simp [hk2]

/-- Equivalence of the modular parameter equation `(1 + k^2)^2 / (k (1 - k^2)) = A` with
the quartic `k^4 + A k^3 + 2 k^2 - A k + 1 = 0`. -/
theorem torsionWall_modular_eq_iff {K : Type*} [Field K] {A k : K}
    (hk : k ≠ 0) (hk2 : 1 - k ^ 2 ≠ 0) :
    (1 + k ^ 2) ^ 2 / (k * (1 - k ^ 2)) = A ↔
      k ^ 4 + A * k ^ 3 + 2 * k ^ 2 - A * k + 1 = 0 := by
  have hden : k * (1 - k ^ 2) ≠ 0 := mul_ne_zero hk hk2
  rw [div_eq_iff hden]
  constructor <;> intro h
  · linear_combination h
  · linear_combination h

/-! ## Part 4: All-Order Pure-Polynomial Iterated Antiderivative Tower `I^m[BR]` (Thm. IV.2) -/

/-- Exact two-term rational recurrence for the coefficients `c_{m, j}` of the
`m`-fold iterated Bring-radical antiderivative polynomial `P_m(y)`. -/
def cBR : ℕ → ℕ → ℚ
  | 0, 0 => 1
  | 0, _ + 1 => 0
  | m + 1, 0 => cBR m 0 / ((m + 2 : ℕ) : ℚ)
  | m + 1, j + 1 => (cBR m (j + 1) + 5 * cBR m j) / ((m + 2 + 4 * (j + 1) : ℕ) : ℚ)

/-- Vanishing of `cBR m j` for `j > m`. -/
theorem cBR_eq_zero_of_lt : ∀ {m j : ℕ}, m < j → cBR m j = 0
  | 0, 0, h => absurd h (Nat.lt_irrefl 0)
  | 0, _ + 1, _ => rfl
  | m + 1, 0, h => absurd h (Nat.not_lt_zero _)
  | m + 1, j + 1, h => by
    have hjm : m < j := Nat.lt_of_succ_lt_succ h
    have hj1m : m < j + 1 := Nat.lt_trans hjm (Nat.lt_succ_self j)
    simp only [cBR, cBR_eq_zero_of_lt hjm, cBR_eq_zero_of_lt hj1m, mul_zero, add_zero, zero_div]

/-- Strict positivity of every in-support coefficient `cBR m j` (`j ≤ m`). -/
theorem cBR_pos : ∀ {m j : ℕ}, j ≤ m → 0 < cBR m j
  | 0, 0, _ => by simp [cBR]
  | 0, _ + 1, h => absurd h (Nat.not_succ_le_zero _)
  | m + 1, 0, _ => by
    simp only [cBR]
    exact div_pos (cBR_pos (Nat.zero_le m)) (by positivity)
  | m + 1, j + 1, h => by
    have hj : j ≤ m := Nat.le_of_succ_le_succ h
    have h1 : 0 ≤ cBR m (j + 1) := by
      by_cases hle : j + 1 ≤ m
      · exact (cBR_pos hle).le
      · rw [cBR_eq_zero_of_lt (Nat.lt_of_not_ge hle)]
    have h2 : 0 < cBR m j := cBR_pos hj
    simp only [cBR]
    exact div_pos (by linarith) (by positivity)

/-- Closed form of the lowest-degree coefficient `c_{m, 0} = 1 / (m + 1)!`. -/
theorem cBR_zero (m : ℕ) : cBR m 0 = 1 / ((m + 1).factorial : ℚ) := by
  induction m with
  | zero => simp [cBR]
  | succ m ih =>
    simp only [cBR, ih, Nat.factorial_succ]
    push_cast
    field_simp
    ring

/-- The `m`-th Bring-radical antiderivative polynomial
`P_m(y) = ∑ j ∈ Finset.range (m + 1), c_{m, j} y^{m + 1 + 4j} ∈ ℚ[y]`. -/
noncomputable def polyBR (m : ℕ) : Polynomial ℚ :=
  ∑ j ∈ Finset.range (m + 1), Polynomial.C (cBR m j) * Polynomial.X ^ (m + 1 + 4 * j)

/-- Base case `P_0(y) = y`. -/
theorem polyBR_zero : polyBR 0 = Polynomial.X := by
  simp [polyBR, cBR]

/-- Every `P_m` vanishes at `0`. -/
theorem polyBR_eval_zero (m : ℕ) : (polyBR m).eval 0 = 0 := by
  simp only [polyBR, Polynomial.eval_finsetSum, Polynomial.eval_mul, Polynomial.eval_C,
    Polynomial.eval_pow, Polynomial.eval_X]
  refine Finset.sum_eq_zero fun j _ => ?_
  have hne : m + 1 + 4 * j ≠ 0 := by omega
  rw [zero_pow hne, mul_zero]

/-- **Theorem IV.2 (All-Order Derivative Tower Identity):**
For every `m : ℕ`, `(polyBR (m + 1)).derivative = polyBR m * (1 + 5 * X ^ 4)`. -/
theorem polyBR_derivative (m : ℕ) :
    (polyBR (m + 1)).derivative = polyBR m * (1 + 5 * Polynomial.X ^ 4) := by
  have hterm : ∀ j : ℕ,
      (Polynomial.C (cBR (m + 1) j) * Polynomial.X ^ (m + 2 + 4 * j)).derivative =
        Polynomial.C (cBR (m + 1) j * ((m + 2 + 4 * j : ℕ) : ℚ)) *
          Polynomial.X ^ (m + 1 + 4 * j) := by
    intro j
    rw [Polynomial.derivative_C_mul, Polynomial.derivative_X_pow]
    have hexp : m + 2 + 4 * j - 1 = m + 1 + 4 * j := by omega
    rw [hexp, ← mul_assoc, ← Polynomial.C_mul]
  rw [polyBR, map_sum]
  simp_rw [hterm]
  rw [Finset.sum_range_succ']
  have h0 : cBR (m + 1) 0 * ((m + 2 + 4 * 0 : ℕ) : ℚ) = cBR m 0 := by
    simp only [cBR, mul_zero, add_zero]
    have hne : ((m + 2 : ℕ) : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    exact div_mul_cancel₀ _ hne
  have hsucc : ∀ j : ℕ,
      cBR (m + 1) (j + 1) * ((m + 2 + 4 * (j + 1) : ℕ) : ℚ) =
        cBR m (j + 1) + 5 * cBR m j := by
    intro j
    simp only [cBR]
    have hne : ((m + 2 + 4 * (j + 1) : ℕ) : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    exact div_mul_cancel₀ _ hne
  rw [h0]
  simp_rw [hsucc, map_add, add_mul, Finset.sum_add_distrib]
  have hpart1 :
      (∑ j ∈ Finset.range (m + 1),
          Polynomial.C (cBR m (j + 1)) * Polynomial.X ^ (m + 1 + 4 * (j + 1))) +
        Polynomial.C (cBR m 0) * Polynomial.X ^ (m + 1 + 4 * 0) = polyBR m := by
    rw [← Finset.sum_range_succ' (fun j => Polynomial.C (cBR m j) * Polynomial.X ^ (m + 1 + 4 * j))
      (m + 1)]
    rw [Finset.sum_range_succ, cBR_eq_zero_of_lt (Nat.lt_succ_self m), map_zero, zero_mul,
      add_zero, polyBR]
  have hpart2 :
      (∑ j ∈ Finset.range (m + 1),
          Polynomial.C (5 * cBR m j) * Polynomial.X ^ (m + 1 + 4 * (j + 1))) =
        polyBR m * (5 * Polynomial.X ^ 4) := by
    rw [polyBR, Finset.sum_mul]
    refine Finset.sum_congr rfl fun j _ => ?_
    have hexp : m + 1 + 4 * (j + 1) = (m + 1 + 4 * j) + 4 := by omega
    rw [hexp, pow_add, map_mul, map_ofNat]
    ring
  rw [add_right_comm, hpart1, hpart2]
  ring

/-- Helper: `HasDerivAt` for evaluating a rational polynomial on `ℝ` via `Polynomial.aeval`. -/
private theorem hasDerivAt_aeval_rat (p : Polynomial ℚ) (x : ℝ) :
    HasDerivAt (fun u : ℝ => Polynomial.aeval u p) (Polynomial.aeval x p.derivative) x := by
  induction p using Polynomial.induction_on' with
  | add p₁ p₂ ih₁ ih₂ =>
    have hfun : (fun u : ℝ => Polynomial.aeval u (p₁ + p₂)) =
        (fun u : ℝ => Polynomial.aeval u p₁ + Polynomial.aeval u p₂) := by
      ext u; exact map_add _ p₁ p₂
    rw [hfun, Polynomial.derivative_add, map_add]
    exact ih₁.add ih₂
  | monomial n a =>
    rw [← Polynomial.C_mul_X_pow_eq_monomial]
    have hfun : (fun u : ℝ => Polynomial.aeval u (Polynomial.C a * Polynomial.X ^ n)) =
        (fun u : ℝ => algebraMap ℚ ℝ a * u ^ n) := by
      ext u; simp [Polynomial.aeval_C, Polynomial.aeval_X]
    rw [hfun, Polynomial.derivative_C_mul, Polynomial.derivative_X_pow]
    have hderiv :
        Polynomial.aeval x
          (Polynomial.C a * (Polynomial.C (n : ℚ) * Polynomial.X ^ (n - 1))) =
        algebraMap ℚ ℝ a * ((n : ℝ) * x ^ (n - 1)) := by
      simp [Polynomial.aeval_C, Polynomial.aeval_X]
    rw [hderiv]
    exact (hasDerivAt_pow n x).const_mul (algebraMap ℚ ℝ a)

/-- **Theorem IV.2 (Real-Analytic Iterated Antiderivative Corollary):**
Along any differentiable branch `y : ℝ → ℝ` satisfying `y(t)^5 + y(t) = t` for all `t`,
the polynomial composition `z ↦ (polyBR (m + 1)).aeval (y z)` has exact derivative
`(polyBR m).aeval (y z)` at `z`. -/
theorem hasDerivAt_polyBR_aeval (m : ℕ) {y : ℝ → ℝ} {y' z : ℝ}
    (hy : HasDerivAt y y' z) (hbr : ∀ t, y t ^ 5 + y t = t) :
    HasDerivAt (fun t => Polynomial.aeval (y t) (polyBR (m + 1)))
      (Polynomial.aeval (y z) (polyBR m)) z := by
  have hcomp_br : HasDerivAt (bringPoly ∘ y) ((5 * y z ^ 4 + 1) * y') z :=
    (hasDerivAt_bringPoly (y z)).comp z hy
  have hfun : bringPoly ∘ y = id := funext hbr
  rw [hfun] at hcomp_br
  have hy'_rel : (5 * y z ^ 4 + 1) * y' = 1 := hcomp_br.unique (hasDerivAt_id z)
  have hpoly : HasDerivAt (fun t => Polynomial.aeval (y t) (polyBR (m + 1)))
      (Polynomial.aeval (y z) (polyBR (m + 1)).derivative * y') z :=
    (hasDerivAt_aeval_rat (polyBR (m + 1)) (y z)).comp z hy
  refine hpoly.congr_deriv ?_
  rw [polyBR_derivative, map_mul, map_add, map_one, map_mul, map_ofNat, map_pow, aeval_X]
  calc Polynomial.aeval (y z) (polyBR m) * (1 + 5 * y z ^ 4) * y'
      = Polynomial.aeval (y z) (polyBR m) * ((5 * y z ^ 4 + 1) * y') := by ring
    _ = Polynomial.aeval (y z) (polyBR m) * 1 := by rw [hy'_rel]
    _ = Polynomial.aeval (y z) (polyBR m) := mul_one _

/-- Explicit `m = 1` polynomial `P_1(y) = (1/2) y^2 + (5/6) y^6`. -/
theorem polyBR_one :
    polyBR 1 = Polynomial.C (1 / 2 : ℚ) * Polynomial.X ^ 2 +
      Polynomial.C (5 / 6 : ℚ) * Polynomial.X ^ 6 := by
  simp only [polyBR, Finset.sum_range_succ, Finset.range_zero, Finset.sum_empty, zero_add]
  have hc0 : cBR 1 0 = 1 / 2 := by norm_num [cBR]
  have hc1 : cBR 1 1 = 5 / 6 := by norm_num [cBR]
  rw [hc0, hc1]

/-- **Theorem IV.2 (`m = 1` Degree-≤ 4 Reduction):**
Whenever `y^5 + y = z`, `P_1(y) = (5/6) z y - (1/3) y^2`. -/
theorem polyBR_one_aeval {y z : ℝ} (h : y ^ 5 + y = z) :
    Polynomial.aeval y (polyBR 1) = (5 / 6 : ℝ) * z * y - (1 / 3 : ℝ) * y ^ 2 := by
  rw [polyBR_one]
  simp only [map_add, map_mul, map_pow, aeval_C, aeval_X, map_div₀, map_one, map_ofNat]
  rw [← h]
  ring

/-- Explicit `m = 2` polynomial `P_2(y) = (1/6) y^3 + (10/21) y^7 + (25/66) y^11`. -/
theorem polyBR_two :
    polyBR 2 = Polynomial.C (1 / 6 : ℚ) * Polynomial.X ^ 3 +
      Polynomial.C (10 / 21 : ℚ) * Polynomial.X ^ 7 +
      Polynomial.C (25 / 66 : ℚ) * Polynomial.X ^ 11 := by
  simp only [polyBR, Finset.sum_range_succ, Finset.range_zero, Finset.sum_empty, zero_add]
  have hc0 : cBR 2 0 = 1 / 6 := by norm_num [cBR]
  have hc1 : cBR 2 1 = 10 / 21 := by norm_num [cBR]
  have hc2 : cBR 2 2 = 25 / 66 := by norm_num [cBR]
  rw [hc0, hc1, hc2]

/-- **Theorem IV.2 (`m = 2` Degree-≤ 4 Reduction):**
Whenever `y^5 + y = z`, `P_2(y) = (25/66) z^2 y - (65/231) z y^2 + (16/231) y^3`. -/
theorem polyBR_two_aeval {y z : ℝ} (h : y ^ 5 + y = z) :
    Polynomial.aeval y (polyBR 2) =
      (25 / 66 : ℝ) * z ^ 2 * y - (65 / 231 : ℝ) * z * y ^ 2 + (16 / 231 : ℝ) * y ^ 3 := by
  rw [polyBR_two]
  simp only [map_add, map_mul, map_pow, aeval_C, aeval_X, map_div₀, map_one, map_ofNat]
  rw [← h]
  ring

/-! ## Part 5: Group-Theoretic Orders & Polynomial Indecomposability (Thms. III.1–III.2) -/

section GroupOrders

/-- Helper: splitting a `Finset` cardinality by a decidable predicate. -/
private lemma card_filter_split {α : Type*} [DecidableEq α] (s : Finset α)
    (p : α → Prop) [DecidablePred p] :
    s.card = (s.filter p).card + (s.filter (fun x => ¬ p x)).card := by
  rw [← Finset.card_union_of_disjoint]
  · congr 1
    ext x
    simp only [Finset.mem_union, Finset.mem_filter]
    by_cases hp : p x <;> simp [hp]
  · exact Finset.disjoint_filter.mpr fun _ _ hp hnp => hnp hp

/-- Explicit cardinality of `GL₂(F)` over any finite field `F`:
`|GL₂(F)| = (|F|^2 - 1) (|F|^2 - |F|)`. -/
theorem card_GL2_field (F : Type*) [Field F] [Fintype F] [DecidableEq F] :
    Fintype.card (Matrix.GeneralLinearGroup (Fin 2) F) =
      (Fintype.card F ^ 2 - 1) * (Fintype.card F ^ 2 - Fintype.card F) := by
  classical
  let q := Fintype.card F
  have hq_ge : 2 ≤ q := Fintype.one_lt_card
  -- Equiv between `GL₂(F)` and `{M : Matrix (Fin 2) (Fin 2) F // M.det ≠ 0}`
  let eGL : Matrix.GeneralLinearGroup (Fin 2) F ≃
      {M : Matrix (Fin 2) (Fin 2) F // M.det ≠ 0} :=
    { toFun := fun g => ⟨g.1, Units.ne_zero (Matrix.GeneralLinearGroup.det g)⟩
      invFun := fun M => Matrix.GeneralLinearGroup.mkOfDetNeZero M.1 M.2
      left_inv := fun g => by ext i j; rfl
      right_inv := fun M => by ext i j; rfl }
  -- Equiv between `Matrix (Fin 2) (Fin 2) F` and `F × F × F × F`
  let eMat : {M : Matrix (Fin 2) (Fin 2) F // M.det ≠ 0} ≃
      {t : F × F × F × F // t.1 * t.2.2.2 - t.2.1 * t.2.2.1 ≠ 0} :=
    { toFun := fun M =>
        ⟨(M.1 0 0, M.1 0 1, M.1 1 0, M.1 1 1), by
          simpa [Matrix.det_fin_two] using M.2⟩
      invFun := fun t =>
        ⟨Matrix.of ![![t.1.1, t.1.2.1], ![t.1.2.2.1, t.1.2.2.2]], by
          simpa [Matrix.det_fin_two] using t.2⟩
      left_inv := fun M => by
        ext i j
        fin_cases i <;> fin_cases j <;> rfl
      right_inv := fun t => by
        rcases t with ⟨⟨a, b, c, d⟩, h⟩
        rfl }
  rw [Fintype.card_congr (eGL.trans eMat)]
  -- Split the fiber over `a = t.1` into `a = 0` and `a ≠ 0`
  let S : Finset (F × F × F × F) :=
    Finset.univ.filter (fun t : F × F × F × F => t.1 * t.2.2.2 - t.2.1 * t.2.2.1 ≠ 0)
  rw [Fintype.card_subtype]
  change S.card = (q ^ 2 - 1) * (q ^ 2 - q)
  have hsplit :
      S.card = (S.filter (fun t => t.1 = 0)).card + (S.filter (fun t => t.1 ≠ 0)).card :=
    card_filter_split S (fun t : F × F × F × F => t.1 = 0)
  -- Count `a = 0`: `b ≠ 0`, `c ≠ 0`, `d` arbitrary -> `(q - 1) * (q - 1) * q`
  have hzero : (S.filter (fun t => t.1 = 0)).card = (q - 1) * (q - 1) * q := by
    let T0 : Finset ({b : F // b ≠ 0} × {c : F // c ≠ 0} × F) := Finset.univ
    have hcard : (S.filter (fun t => t.1 = 0)).card = T0.card := by
      refine Finset.card_bij
        (fun t ht =>
          (⟨t.2.1, by
              simp only [S, Finset.mem_filter, Finset.mem_univ, true_and] at ht
              intro hb; apply ht.1; simp [ht.2, hb]⟩,
           ⟨t.2.2.1, by
              simp only [S, Finset.mem_filter, Finset.mem_univ, true_and] at ht
              intro hc; apply ht.1; simp [ht.2, hc]⟩,
           t.2.2.2))
        (fun _ _ => Finset.mem_univ _)
        (fun t₁ ht₁ t₂ ht₂ h => by
          simp only [S, Finset.mem_filter, Finset.mem_univ, true_and] at ht₁ ht₂
          rcases t₁ with ⟨a₁, b₁, c₁, d₁⟩
          rcases t₂ with ⟨a₂, b₂, c₂, d₂⟩
          dsimp only at ht₁ ht₂
          simp only [Prod.mk.injEq, Subtype.mk.injEq] at h
          rcases h with ⟨rfl, rfl, rfl⟩
          rw [ht₁.2, ht₂.2])
        (fun ⟨⟨b, hb⟩, ⟨c, hc⟩, d⟩ _ =>
          ⟨(0, b, c, d), by
            simp only [S, Finset.mem_filter, Finset.mem_univ, true_and, zero_mul, zero_sub,
              neg_ne_zero]
            exact ⟨mul_ne_zero hb hc, trivial⟩,
            rfl⟩)
    rw [hcard, Finset.card_univ, Fintype.card_prod, Fintype.card_prod,
      Fintype.card_subtype_compl, Fintype.card_subtype_eq]
    change (q - 1) * ((q - 1) * q) = (q - 1) * (q - 1) * q
    ring
  -- Count `a ≠ 0`: `a ≠ 0`, `b, c` arbitrary, `d ≠ a⁻¹ * (b * c)` -> `(q - 1) * q * q * (q - 1)`
  have hnonzero : (S.filter (fun t => t.1 ≠ 0)).card = (q - 1) * q * q * (q - 1) := by
    let T1 : Finset ({a : F // a ≠ 0} × F × F × {u : F // u ≠ 0}) := Finset.univ
    have hcard : (S.filter (fun t => t.1 ≠ 0)).card = T1.card := by
      refine Finset.card_bij
        (fun t ht =>
          (⟨t.1, (Finset.mem_filter.mp ht).2⟩,
           t.2.1,
           t.2.2.1,
           ⟨t.1 * t.2.2.2 - t.2.1 * t.2.2.1,
             (Finset.mem_filter.mp (Finset.mem_filter.mp ht).1).2⟩))
        (fun _ _ => Finset.mem_univ _)
        (fun t₁ ht₁ t₂ ht₂ h => by
          simp only [S, Finset.mem_filter, Finset.mem_univ, true_and] at ht₁ ht₂
          rcases t₁ with ⟨a₁, b₁, c₁, d₁⟩
          rcases t₂ with ⟨a₂, b₂, c₂, d₂⟩
          dsimp only at ht₁ ht₂
          simp only [Prod.mk.injEq, Subtype.mk.injEq] at h
          rcases h with ⟨rfl, rfl, rfl, hd⟩
          have hd' : d₁ = d₂ := by
            have : a₁ * d₁ = a₁ * d₂ := sub_left_inj.mp hd
            exact mul_left_cancel₀ ht₁.2 this
          simp [hd'])
        (fun ⟨⟨a, ha⟩, b, c, ⟨u, hu⟩⟩ _ =>
          ⟨(a, b, c, a⁻¹ * (u + b * c)), by
            simp only [S, Finset.mem_filter, Finset.mem_univ, true_and]
            refine ⟨?_, ha⟩
            have hmul : a * (a⁻¹ * (u + b * c)) - b * c = u := by
              rw [← mul_assoc, mul_inv_cancel₀ ha, one_mul, add_sub_cancel_right]
            rw [hmul]
            exact hu,
            by
              simp only [Prod.mk.injEq, Subtype.mk.injEq, true_and]
              rw [← mul_assoc, mul_inv_cancel₀ ha, one_mul, add_sub_cancel_right]⟩)
    rw [hcard, Finset.card_univ, Fintype.card_prod, Fintype.card_prod, Fintype.card_prod,
      Fintype.card_subtype_compl, Fintype.card_subtype_eq]
    ring
  rw [hsplit, hzero, hnonzero]
  zify [show 1 ≤ q by omega, show 1 ≤ q ^ 2 by nlinarith, show q ≤ q ^ 2 by nlinarith]
  ring

/-- Explicit cardinality of `SL₂(F)` over any finite field `F`:
`|SL₂(F)| = |F| (|F|^2 - 1)`. -/
theorem card_SL2_field (F : Type*) [Field F] [Fintype F] [DecidableEq F] :
    Fintype.card (Matrix.SpecialLinearGroup (Fin 2) F) =
      Fintype.card F * (Fintype.card F ^ 2 - 1) := by
  classical
  let q := Fintype.card F
  have hq_ge : 2 ≤ q := Fintype.one_lt_card
  let eSL : Matrix.SpecialLinearGroup (Fin 2) F ≃
      {t : F × F × F × F // t.1 * t.2.2.2 - t.2.1 * t.2.2.1 = 1} :=
    { toFun := fun g =>
        ⟨(g.1 0 0, g.1 0 1, g.1 1 0, g.1 1 1), by
          rw [← Matrix.det_fin_two]
          exact g.2⟩
      invFun := fun t =>
        ⟨Matrix.of ![![t.1.1, t.1.2.1], ![t.1.2.2.1, t.1.2.2.2]], by
          simpa [Matrix.det_fin_two] using t.2⟩
      left_inv := fun g => by
        ext i j
        fin_cases i <;> fin_cases j <;> rfl
      right_inv := fun t => by
        rcases t with ⟨⟨a, b, c, d⟩, h⟩
        rfl }
  rw [Fintype.card_congr eSL]
  let S : Finset (F × F × F × F) :=
    Finset.univ.filter (fun t : F × F × F × F => t.1 * t.2.2.2 - t.2.1 * t.2.2.1 = 1)
  rw [Fintype.card_subtype]
  change S.card = q * (q ^ 2 - 1)
  have hsplit :
      S.card = (S.filter (fun t => t.1 = 0)).card + (S.filter (fun t => t.1 ≠ 0)).card :=
    card_filter_split S (fun t : F × F × F × F => t.1 = 0)
  -- Count `a = 0`: `b ≠ 0`, `c = -b⁻¹`, `d` arbitrary -> `(q - 1) * q`
  have hzero : (S.filter (fun t => t.1 = 0)).card = (q - 1) * q := by
    let T0 : Finset ({b : F // b ≠ 0} × F) := Finset.univ
    have hcard : (S.filter (fun t => t.1 = 0)).card = T0.card := by
      refine Finset.card_bij
        (fun t ht =>
          (⟨t.2.1, by
              simp only [S, Finset.mem_filter, Finset.mem_univ, true_and] at ht
              intro hb
              have h01 : (0 : F) = 1 := by simpa [ht.2, hb] using ht.1
              exact zero_ne_one h01⟩,
           t.2.2.2))
        (fun _ _ => Finset.mem_univ _)
        (fun t₁ ht₁ t₂ ht₂ h => by
          simp only [S, Finset.mem_filter, Finset.mem_univ, true_and] at ht₁ ht₂
          rcases t₁ with ⟨a₁, b₁, c₁, d₁⟩
          rcases t₂ with ⟨a₂, b₂, c₂, d₂⟩
          dsimp only at ht₁ ht₂
          simp only [Prod.mk.injEq, Subtype.mk.injEq] at h
          rcases h with ⟨rfl, rfl⟩
          have hb : b₁ ≠ 0 := by
            intro hb0
            have h01 : (0 : F) = 1 := by simpa [ht₁.2, hb0] using ht₁.1
            exact zero_ne_one h01
          have hc1 : b₁ * c₁ = -1 := by
            have := ht₁.1; rw [ht₁.2, zero_mul, zero_sub] at this; exact neg_eq_iff_eq_neg.mp this
          have hc2 : b₁ * c₂ = -1 := by
            have := ht₂.1; rw [ht₂.2, zero_mul, zero_sub] at this; exact neg_eq_iff_eq_neg.mp this
          have hc : c₁ = c₂ := mul_left_cancel₀ hb (hc1.trans hc2.symm)
          rw [ht₁.2, ht₂.2, hc])
        (fun ⟨⟨b, hb⟩, d⟩ _ =>
          ⟨(0, b, -b⁻¹, d), by
            simp only [S, Finset.mem_filter, Finset.mem_univ, true_and, zero_mul, zero_sub,
              mul_neg, neg_neg, mul_inv_cancel₀ hb],
            rfl⟩)
    rw [hcard, Finset.card_univ, Fintype.card_prod, Fintype.card_subtype_compl,
      Fintype.card_subtype_eq]
  -- Count `a ≠ 0`: `a ≠ 0`, `b, c` arbitrary, `d = a⁻¹ * (1 + b * c)` -> `(q - 1) * q * q`
  have hnonzero : (S.filter (fun t => t.1 ≠ 0)).card = (q - 1) * q * q := by
    let T1 : Finset ({a : F // a ≠ 0} × F × F) := Finset.univ
    have hcard : (S.filter (fun t => t.1 ≠ 0)).card = T1.card := by
      refine Finset.card_bij
        (fun t ht => (⟨t.1, (Finset.mem_filter.mp ht).2⟩, t.2.1, t.2.2.1))
        (fun _ _ => Finset.mem_univ _)
        (fun t₁ ht₁ t₂ ht₂ h => by
          simp only [S, Finset.mem_filter, Finset.mem_univ, true_and] at ht₁ ht₂
          rcases t₁ with ⟨a₁, b₁, c₁, d₁⟩
          rcases t₂ with ⟨a₂, b₂, c₂, d₂⟩
          dsimp only at ht₁ ht₂
          simp only [Prod.mk.injEq, Subtype.mk.injEq] at h
          rcases h with ⟨rfl, rfl, rfl⟩
          have hd : a₁ * d₁ = a₁ * d₂ := sub_left_inj.mp (ht₁.1.trans ht₂.1.symm)
          simp [mul_left_cancel₀ ht₁.2 hd])
        (fun ⟨⟨a, ha⟩, b, c⟩ _ =>
          ⟨(a, b, c, a⁻¹ * (1 + b * c)), by
            simp only [S, Finset.mem_filter, Finset.mem_univ, true_and]
            refine ⟨?_, ha⟩
            rw [← mul_assoc, mul_inv_cancel₀ ha, one_mul, add_sub_cancel_right],
            rfl⟩)
    rw [hcard, Finset.card_univ, Fintype.card_prod, Fintype.card_prod,
      Fintype.card_subtype_compl, Fintype.card_subtype_eq]
    ring
  rw [hsplit, hzero, hnonzero]
  zify [show 1 ≤ q by omega, show 1 ≤ q ^ 2 by nlinarith]
  ring

/-- **Theorem III.2 (`|GL₂(𝔽₅)| = 480`):**
Modulo the 4-element center `𝔽₅ˣ`, `|PGL₂(𝔽₅)| = 480 / 4 = 120 = |S₅|`. -/
theorem card_GL2_ZMod5 :
    Fintype.card (Matrix.GeneralLinearGroup (Fin 2) (ZMod 5)) = 480 := by
  have : Fact (Nat.Prime 5) := ⟨by decide⟩
  have h := card_GL2_field (ZMod 5)
  rw [ZMod.card] at h
  exact (Fintype.card_congr (Equiv.refl _)).trans h

/-- **Theorem III.2 (`|SL₂(𝔽₅)| = 120`):**
Modulo the 2-element center `{±I}`, `|PSL₂(𝔽₅)| = 120 / 2 = 60 = |A₅|`. -/
theorem card_SL2_ZMod5 :
    Fintype.card (Matrix.SpecialLinearGroup (Fin 2) (ZMod 5)) = 120 := by
  have : Fact (Nat.Prime 5) := ⟨by decide⟩
  have h := card_SL2_field (ZMod 5)
  rw [ZMod.card] at h
  exact (Fintype.card_congr (Equiv.refl _)).trans h

/-- **Theorem III.2 (`|S₅| = 120`).** -/
theorem card_perm_fin5 :
    Fintype.card (Equiv.Perm (Fin 5)) = 120 := by
  rw [Fintype.card_perm, Fintype.card_fin]
  decide

/-- **Theorem III.2 (`|A₅| = 60`).** -/
theorem card_alternatingGroup_fin5 :
    Fintype.card (alternatingGroup (Fin 5)) = 60 := by
  have hsurj : Function.Surjective (Equiv.Perm.sign : Equiv.Perm (Fin 5) →* ℤˣ) := by
    intro u
    rcases Int.units_eq_one_or u with rfl | rfl
    · exact ⟨1, map_one _⟩
    · exact ⟨Equiv.swap (0 : Fin 5) 1, Equiv.Perm.sign_swap (by decide)⟩
  have hmul := Subgroup.card_mul_index (alternatingGroup (Fin 5))
  have hidx : (alternatingGroup (Fin 5)).index = 2 := by
    rw [Subgroup.index]
    have e := QuotientGroup.quotientKerEquivOfSurjective
      (Equiv.Perm.sign : Equiv.Perm (Fin 5) →* ℤˣ) hsurj
    change Nat.card (Equiv.Perm (Fin 5) ⧸ (Equiv.Perm.sign : Equiv.Perm (Fin 5) →* ℤˣ).ker) = 2
    rw [Nat.card_congr e.toEquiv, Nat.card_eq_fintype_card]
    decide
  have hcard : Nat.card (Equiv.Perm (Fin 5)) = 120 := by
    rw [Nat.card_eq_fintype_card, card_perm_fin5]
  rw [Nat.card_eq_fintype_card, hidx, hcard] at hmul
  omega

/-- Exact order matching for Pillar 1:
`|GL₂(𝔽₅)| / 4 = |S₅|` and `|SL₂(𝔽₅)| / 2 = |A₅|`. -/
theorem card_PGL2_PSL2_eq_S5_A5 :
    Fintype.card (Matrix.GeneralLinearGroup (Fin 2) (ZMod 5)) / 4 =
      Fintype.card (Equiv.Perm (Fin 5)) ∧
    Fintype.card (Matrix.SpecialLinearGroup (Fin 2) (ZMod 5)) / 2 =
      Fintype.card (alternatingGroup (Fin 5)) := by
  rw [card_GL2_ZMod5, card_SL2_ZMod5, card_perm_fin5, card_alternatingGroup_fin5]
  norm_num

end GroupOrders

section Indecomposability

/-- Helper: `natDegree` bound on a monomial multiple `C c * h ^ i`. -/
private theorem coeff_C_mul_pow_eq_zero_of_lt {K : Type*} [Field K]
    (c : K) (h : Polynomial K) (i N : ℕ) (hN : i * h.natDegree < N) :
    (Polynomial.C c * h ^ i).coeff N = 0 := by
  apply Polynomial.coeff_eq_zero_of_natDegree_lt
  calc (Polynomial.C c * h ^ i).natDegree
      ≤ (Polynomial.C c).natDegree + (h ^ i).natDegree := Polynomial.natDegree_mul_le
    _ = (h ^ i).natDegree := by simp
    _ ≤ i * h.natDegree := Polynomial.natDegree_pow_le
    _ < N := hN

/-- Helper: `natDegree` bound on binomial terms `(C b * X^m)^r * q^(d-r) * C k`. -/
private theorem coeff_binom_term_eq_zero {K : Type*} [Field K]
    (b : K) (q : Polynomial K) (m r s c N : ℕ)
    (hN : r * m + s * q.natDegree < N) :
    ((Polynomial.C b * Polynomial.X ^ m) ^ r * q ^ s * (c : Polynomial K)).coeff N = 0 := by
  apply Polynomial.coeff_eq_zero_of_natDegree_lt
  calc ((Polynomial.C b * Polynomial.X ^ m) ^ r * q ^ s * (c : Polynomial K)).natDegree
      ≤ ((Polynomial.C b * Polynomial.X ^ m) ^ r * q ^ s).natDegree +
          (c : Polynomial K).natDegree := Polynomial.natDegree_mul_le
    _ = ((Polynomial.C b * Polynomial.X ^ m) ^ r * q ^ s).natDegree := by
          rw [← Polynomial.C_eq_natCast, Polynomial.natDegree_C, add_zero]
    _ ≤ ((Polynomial.C b * Polynomial.X ^ m) ^ r).natDegree + (q ^ s).natDegree :=
          Polynomial.natDegree_mul_le
    _ ≤ r * (Polynomial.C b * Polynomial.X ^ m).natDegree + s * q.natDegree :=
          add_le_add Polynomial.natDegree_pow_le Polynomial.natDegree_pow_le
    _ ≤ r * m + s * q.natDegree := by
          gcongr
          calc (Polynomial.C b * Polynomial.X ^ m).natDegree
              ≤ (Polynomial.C b).natDegree + (Polynomial.X ^ m).natDegree :=
                Polynomial.natDegree_mul_le
            _ ≤ 0 + m := by simp
            _ = m := zero_add m
    _ < N := hN

/-- **Theorem III.1 (Universal Polynomial Indecomposability of `X^n + X`):**
Over any field `K` of characteristic `0` and for every integer `n ≥ 2`, the polynomial
`X^n + X` is indecomposable: there do not exist `g, h ∈ K[X]` with `deg g ≥ 2` and
`deg h ≥ 2` such that `g(h(X)) = X^n + X`. -/
theorem poly_X_pow_add_X_indecomposable {K : Type*} [Field K] [CharZero K]
    {n : ℕ} (hn : 2 ≤ n) (g h : Polynomial K)
    (hg : 2 ≤ g.natDegree) (hh : 2 ≤ h.natDegree) :
    g.comp h ≠ Polynomial.X ^ n + Polynomial.X := by
  classical
  intro hcomp
  -- Shift `h` to `h₁ = h - C (h.coeff 0)` so `h₁.coeff 0 = 0`, absorbing the constant into `g₁`.
  let c0 : K := h.coeff 0
  let h₁ : Polynomial K := h - Polynomial.C c0
  let g₁ : Polynomial K := g.comp (Polynomial.X + Polynomial.C c0)
  have hcomp₁ : g₁.comp h₁ = Polynomial.X ^ n + Polynomial.X := by
    rw [Polynomial.comp_assoc]
    have hshift : (Polynomial.X + Polynomial.C c0).comp h₁ = h := by
      simp [h₁, Polynomial.add_comp, Polynomial.X_comp, Polynomial.C_comp]
    rw [hshift, hcomp]
  have hh₁_deg : h₁.natDegree = h.natDegree := by
    have hlt : (Polynomial.C c0).natDegree < h.natDegree := by
      simp; omega
    exact Polynomial.natDegree_sub_eq_left_of_natDegree_lt hlt
  have hg₁_deg : g₁.natDegree = g.natDegree := by
    rw [Polynomial.natDegree_comp]
    have hlin : (Polynomial.X + Polynomial.C c0).natDegree = 1 := by
      rw [Polynomial.natDegree_add_eq_left_of_natDegree_lt] <;> simp
    rw [hlin, mul_one]
  set d : ℕ := g₁.natDegree
  set m : ℕ := h₁.natDegree
  have hd : 2 ≤ d := by omega
  have hm : 2 ≤ m := by omega
  have hh₁_zero : h₁.coeff 0 = 0 := by simp [h₁, c0]
  have hdeg_xn : (Polynomial.X ^ n + Polynomial.X : Polynomial K).natDegree = n := by
    rw [Polynomial.natDegree_add_eq_left_of_natDegree_lt]
    · simp
    · simp; omega
  have hdm : d * m = n := by
    have h1 := congrArg Polynomial.natDegree hcomp₁
    rw [Polynomial.natDegree_comp, hdeg_xn] at h1
    exact h1
  have hg₁_ne : g₁ ≠ 0 := by
    intro h0
    have hd0 : d = 0 := by simp [d, h0]
    omega
  have hh₁_ne : h₁ ≠ 0 := by
    intro h0
    have hm0 : m = 0 := by simp [m, h0]
    omega
  set a : K := g₁.leadingCoeff
  set b : K := h₁.leadingCoeff
  have ha : a ≠ 0 := Polynomial.leadingCoeff_ne_zero.mpr hg₁_ne
  have hb : b ≠ 0 := Polynomial.leadingCoeff_ne_zero.mpr hh₁_ne
  -- Case split on whether `h₁` has any nonzero intermediate coefficient `1 ≤ k < m`.
  by_cases hex : ∃ k ∈ Finset.Ico 1 m, h₁.coeff k ≠ 0
  · -- Case 2: pick the largest index `j ∈ [1, m)` with `h₁.coeff j ≠ 0`.
    let J : Finset ℕ := (Finset.Ico 1 m).filter (fun k => h₁.coeff k ≠ 0)
    have hJne : J.Nonempty := by
      rcases hex with ⟨k, hk, hne⟩
      exact ⟨k, Finset.mem_filter.mpr ⟨hk, hne⟩⟩
    let j : ℕ := J.max' hJne
    have hj_mem : j ∈ J := Finset.max'_mem J hJne
    have hj_Ico : j ∈ Finset.Ico 1 m := (Finset.mem_filter.mp hj_mem).1
    have hj_ge : 1 ≤ j := (Finset.mem_Ico.mp hj_Ico).1
    have hj_lt : j < m := (Finset.mem_Ico.mp hj_Ico).2
    have hj_ne : h₁.coeff j ≠ 0 := (Finset.mem_filter.mp hj_mem).2
    have hj_max : ∀ r, j < r → r < m → h₁.coeff r = 0 := by
      intro r hr1 hr2
      by_contra hne
      have hrJ : r ∈ J :=
        Finset.mem_filter.mpr ⟨Finset.mem_Ico.mpr ⟨by omega, hr2⟩, hne⟩
      have hle : r ≤ j := Finset.le_max' J r hrJ
      omega
    -- Decompose `h₁ = C b * X^m + q` where `q` has degree `j`.
    let q : Polynomial K := ∑ k ∈ Finset.range (j + 1), Polynomial.C (h₁.coeff k) * Polynomial.X ^ k
    have hq_coeff : ∀ k, q.coeff k = if k ≤ j then h₁.coeff k else 0 := by
      intro k
      simp only [q, Polynomial.finsetSum_coeff, Polynomial.coeff_C_mul_X_pow]
      rw [Finset.sum_ite_eq (Finset.range (j + 1)) k]
      simp [Finset.mem_range]
    have hh₁_eq : h₁ = Polynomial.C b * Polynomial.X ^ m + q := by
      ext k
      rw [Polynomial.coeff_add, Polynomial.coeff_C_mul_X_pow, hq_coeff]
      by_cases hkm : k = m
      · subst hkm
        have hnot : ¬ m ≤ j := by omega
        simp only [↓reduceIte, hnot, add_zero]
        rfl
      · simp only [hkm, ↓reduceIte, zero_add]
        by_cases hkj : k ≤ j
        · simp [hkj]
        · simp only [hkj, ↓reduceIte]
          by_cases hkl : k < m
          · exact hj_max k (by omega) hkl
          · exact Polynomial.coeff_eq_zero_of_natDegree_lt (by omega)
    have hq_deg : q.natDegree = j := by
      refine le_antisymm ?_ ?_
      · refine Polynomial.natDegree_le_iff_coeff_eq_zero.mpr fun k hk => ?_
        rw [hq_coeff]
        simp [show ¬ k ≤ j by omega]
      · refine Polynomial.le_natDegree_of_ne_zero ?_
        rw [hq_coeff]
        simpa using hj_ne
    -- Target exponent `N = (d - 1) * m + j`: nonzero in `g₁.comp h₁`, zero in `X^n + X`.
    set N : ℕ := (d - 1) * m + j
    have hN_gt1 : 1 < N := by
      have : 1 * m ≤ (d - 1) * m := Nat.mul_le_mul_right m (by omega)
      omega
    have hN_ltn : N < n := by
      calc N = (d - 1) * m + j := rfl
        _ < (d - 1) * m + m := by omega
        _ = d * m := by
          have : (d - 1) * m + m = (d - 1 + 1) * m := by ring
          rw [this, Nat.sub_add_cancel (by omega)]
        _ = n := hdm
    have hrhs : (Polynomial.X ^ n + Polynomial.X : Polynomial K).coeff N = 0 := by
      rw [Polynomial.coeff_add, Polynomial.coeff_X_pow, Polynomial.coeff_X]
      simp [show N ≠ n by omega, show (1 : ℕ) ≠ N by omega]
    -- Compute `(g₁.comp h₁).coeff N` via the leading term `C a * h₁ ^ d`.
    have hg₁_comp_eq :
        g₁.comp h₁ = ∑ i ∈ Finset.range (d + 1), Polynomial.C (g₁.coeff i) * h₁ ^ i := by
      rw [Polynomial.comp_eq_sum_left, Polynomial.sum_def]
      refine Finset.sum_subset (fun i hi => ?_) (fun i _ hi => ?_)
      · rw [Finset.mem_range, Nat.lt_succ_iff]
        exact Polynomial.le_natDegree_of_mem_supp i hi
      · rw [Polynomial.mem_support_iff, not_not] at hi
        simp [hi]
    have hlhs_lead : (g₁.comp h₁).coeff N = a * (h₁ ^ d).coeff N := by
      rw [hg₁_comp_eq, Polynomial.finsetSum_coeff, Finset.sum_range_succ]
      have hlow :
          ∑ i ∈ Finset.range d, (Polynomial.C (g₁.coeff i) * h₁ ^ i).coeff N = 0 := by
        refine Finset.sum_eq_zero fun i hi => ?_
        have hi_le : i ≤ d - 1 := by
          rw [Finset.mem_range] at hi; omega
        refine coeff_C_mul_pow_eq_zero_of_lt _ h₁ i N ?_
        change i * m < N
        have : i * m ≤ (d - 1) * m := Nat.mul_le_mul_right m hi_le
        omega
      rw [hlow, zero_add, Polynomial.coeff_C_mul]
      rfl
    -- Compute `(h₁ ^ d).coeff N` via the binomial expansion of `(C b * X^m + q) ^ d`.
    have hhd_coeff : (h₁ ^ d).coeff N = b ^ (d - 1) * h₁.coeff j * (d : K) := by
      conv_lhs => rw [hh₁_eq]
      rw [add_pow, Polynomial.finsetSum_coeff]
      have hmem : d - 1 ∈ Finset.range (d + 1) := by
        rw [Finset.mem_range]; omega
      rw [Finset.sum_eq_single (d - 1)]
      · have hd1 : d - (d - 1) = 1 := by omega
        have hch : d.choose (d - 1) = d := by
          rw [← Nat.choose_symm (by omega : d - 1 ≤ d), hd1, Nat.choose_one_right]
        rw [hd1, pow_one, hch]
        have hterm :
            (Polynomial.C b * Polynomial.X ^ m) ^ (d - 1) * q * (d : Polynomial K) =
              Polynomial.C (b ^ (d - 1) * (d : K)) * (Polynomial.X ^ ((d - 1) * m) * q) := by
          rw [mul_pow, ← pow_mul, ← map_pow, ← Polynomial.C_eq_natCast, map_mul]
          ring
        rw [hterm, Polynomial.coeff_C_mul, show N = (d - 1) * m + j from rfl,
          Polynomial.coeff_X_pow_mul']
        simp only [Nat.le_add_right, ↓reduceIte, Nat.add_sub_cancel_left, hq_coeff, le_rfl]
        ring
      · intro r hr hne
        rw [Finset.mem_range] at hr
        by_cases hrd : r = d
        · subst hrd
          rw [Nat.sub_self, pow_zero, mul_one, Nat.choose_self, Nat.cast_one, mul_one,
            mul_pow, ← pow_mul, ← map_pow, Polynomial.coeff_C_mul_X_pow]
          have hNeq : N ≠ m * d := by rw [mul_comm]; omega
          simp [hNeq]
        · have hrle : r ≤ d - 2 := by omega
          refine coeff_binom_term_eq_zero b q m r (d - r) (d.choose r) N ?_
          rw [hq_deg]
          have h1 : (d - 1 - r) * j < (d - 1 - r) * m :=
            Nat.mul_lt_mul_of_pos_left hj_lt (by omega)
          have h2 : r * m + (d - r) * j = r * m + (d - 1 - r) * j + j := by
            have : d - r = (d - 1 - r) + 1 := by omega
            rw [this, add_mul, one_mul, add_assoc]
          have h3 : (d - 1) * m = r * m + (d - 1 - r) * m := by
            rw [← add_mul, Nat.add_sub_cancel' (by omega : r ≤ d - 1)]
          omega
      · intro hnot; exact absurd hmem hnot
    have hcoeff_eq : (g₁.comp h₁).coeff N = (Polynomial.X ^ n + Polynomial.X).coeff N :=
      congrArg (fun p => p.coeff N) hcomp₁
    rw [hlhs_lead, hhd_coeff, hrhs] at hcoeff_eq
    have hdK : (d : K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    have hnz : a * (b ^ (d - 1) * h₁.coeff j * (d : K)) ≠ 0 :=
      mul_ne_zero ha (mul_ne_zero (mul_ne_zero (pow_ne_zero _ hb) hj_ne) hdK)
    exact hnz hcoeff_eq
  · -- Case 1: all intermediate coefficients vanish, so `h₁ = C b * X^m`.
    push Not at hex
    have hh₁_mono : h₁ = Polynomial.C b * Polynomial.X ^ m := by
      ext k
      rw [Polynomial.coeff_C_mul_X_pow]
      by_cases hkm : k = m
      · subst hkm
        simp only [↓reduceIte]
        rfl
      · simp only [hkm, ↓reduceIte]
        by_cases hk0 : k = 0
        · subst hk0; exact hh₁_zero
        · by_cases hkl : k < m
          · exact hex k (Finset.mem_Ico.mpr ⟨by omega, hkl⟩)
          · exact Polynomial.coeff_eq_zero_of_natDegree_lt (by omega)
    have hlhs1 : (g₁.comp h₁).coeff 1 = 0 := by
      rw [hh₁_mono, Polynomial.comp_eq_sum_left, Polynomial.sum_def, Polynomial.finsetSum_coeff]
      refine Finset.sum_eq_zero fun i _ => ?_
      rw [mul_pow, ← pow_mul, ← map_pow, ← mul_assoc, ← map_mul, Polynomial.coeff_C_mul_X_pow]
      have hne : (1 : ℕ) ≠ m * i := by
        rcases i with _ | i
        · simp
        · have : m * (i + 1) ≥ 2 := by nlinarith
          omega
      simp [hne]
    have hrhs1 : (Polynomial.X ^ n + Polynomial.X : Polynomial K).coeff 1 = 1 := by
      rw [Polynomial.coeff_add, Polynomial.coeff_X_pow, Polynomial.coeff_X]
      simp [show (1 : ℕ) ≠ n by omega]
    have hcoeff1 := congrArg (fun p => p.coeff 1) hcomp₁
    rw [hlhs1, hrhs1] at hcoeff1
    exact zero_ne_one hcoeff1

end Indecomposability

end Hyperops.Groups.Quintic5D
