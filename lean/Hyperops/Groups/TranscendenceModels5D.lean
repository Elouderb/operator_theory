/-
# Transcendence-Forcing Calculus, Disjunction-Independence Algebra,
# and Generalized Complex Contraction `𝔸_κ` (5D Collapsed Master Space)

Formalizes the core algebraic, analytic, and model-theoretic results from:
- `theorems/transcendental_operations_forcing_5d.md` (Thms. I.1–I.2)
- `theorems/disjunction_independence_models_5d.md` (Def. I.1 & Lemma I.1)
- `theorems/arithmetic_elliptic_pi_synthesis_5d.md` (Thm. II.2)
- `theorems/dual_numbers_5d.md` (Thms. II.1 & IV.2)

## Contents

1. **Part 1 — Exact 2-Rank Elimination, 5-Case Convexity/Unique-Inflection Engine,
   & 3-Rank Integer-Output Sharpness Witness:**
   * `two_rank_elim_sum`, `two_rank_elim_prod`
   * `fLog`, `fLog'`, `fLog''`, `hasDerivAt_fLog`, `hasDerivAt_fLog_deriv`
   * `fLog''_neg_of_pos`, `fLog''_pos_of_neg_K`, `fLog''_eq_of_S0_zero`,
     `fLog''_eq_zero_iff`, `fLog''_neg_of_case5_lt`, `fLog''_pos_of_case5_gt`
   * `exists_second_deriv_eq_zero_of_three_roots`,
     `exists_two_second_deriv_eq_zero_of_four_roots`,
     `not_three_collinear_of_deriv2_ne_zero`,
     `not_four_collinear_of_deriv2_unique_root`
   * `fLog_not_three_collinear_of_pos`, `fLog_not_three_collinear_of_neg_K`,
     `fLog_not_four_collinear_case5`
   * `three_rank_parametric_witness`, `three_rank_witness_1_3_9`

2. **Part 2 — Schanuel Predimension, Strong-Six Matrix Rank Criterion,
   & Exact Dirichlet Self-Power Log-Elimination:**
   * `schanuelPredim`, `sch3_rules_out_deficit`
   * `matrix2x3_rank_one_iff_ratio`, `matrix2x2_rank_one_iff_ratio`
   * `dirichlet_log2_elim`, `dirichlet_log3_elim`,
     `dirichlet_pi_log2_elim`, `dirichlet_pi_log3_elim`

3. **Part 3 — Generalized Complex Algebra `𝔸_κ = ℝ[j]/(j² = κ)`
   & Frozen-Real `(2, 2)` Dual Drift:**
   * `GenComplex κ` with `CommRing (GenComplex κ)`
   * `GenComplex.j`, `GenComplex.conj`, `GenComplex.normSq`
   * `conj_mul`, `mul_conj`, `normSq_mul`
   * Specializations `j_sq_complex` (`κ = -1`), `j_sq_dual` (`κ = 0`),
     `j_sq_split` (`κ = +1`), split-complex idempotents `ePlus`, `eMinus`
     and two-sheet decoupling `split_decomp`
   * Dual Strip-1 degeneracy locus `dual_tangent_L1_iff`
   * Frozen-real `(2, 2)` dual drift `phi1Deriv`, `dual_drift_two_two`,
     `dual_drift_two_two_at_zero`, `dual_drift_two_two_at_one`,
     and general `L₁` Möbius dual drift `dual_drift_L1_mobius`

Zero `sorry`s, zero custom axioms.
-/
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Tactic

namespace Hyperops.Groups.TranscendenceModels5D

open Real Set

/-! ## Part 1 — Exact 2-Rank Elimination, Convexity/Unique-Inflection Engine,
    & 3-Rank Integer-Output Sharpness Witness -/

/-- **2-Rank Elimination (Sum / Primal Invariant `A`):**
If `α₁ * (A - u₁) = log (u₁ / B)` and `α₂ * (A - u₂) = log (u₂ / B)` with `α₁ ≠ α₂`
and `B, u₁, u₂ > 0`, then `A` is uniquely determined in closed logarithmic form. -/
theorem two_rank_elim_sum {A B u₁ u₂ α₁ α₂ : ℝ}
    (hB : 0 < B) (hu₁ : 0 < u₁) (hu₂ : 0 < u₂) (hα : α₁ ≠ α₂)
    (h1 : α₁ * (A - u₁) = Real.log (u₁ / B))
    (h2 : α₂ * (A - u₂) = Real.log (u₂ / B)) :
    A = (α₁ * u₁ - α₂ * u₂ + Real.log (u₁ / u₂)) / (α₁ - α₂) := by
  have h1' : α₁ * (A - u₁) = Real.log u₁ - Real.log B := by
    rwa [Real.log_div hu₁.ne' hB.ne'] at h1
  have h2' : α₂ * (A - u₂) = Real.log u₂ - Real.log B := by
    rwa [Real.log_div hu₂.ne' hB.ne'] at h2
  have hlog : Real.log (u₁ / u₂) = Real.log u₁ - Real.log u₂ :=
    Real.log_div hu₁.ne' hu₂.ne'
  have hsub : α₁ - α₂ ≠ 0 := sub_ne_zero.mpr hα
  rw [eq_div_iff hsub]
  linarith

/-- **2-Rank Elimination (Product / Multiplicative Invariant `B`):**
Under the same two Strip-1 equations, `B` is uniquely determined in closed
exponential-logarithmic form. -/
theorem two_rank_elim_prod {A B u₁ u₂ α₁ α₂ : ℝ}
    (hB : 0 < B) (hu₁ : 0 < u₁) (hu₂ : 0 < u₂) (hα : α₁ ≠ α₂)
    (h1 : α₁ * (A - u₁) = Real.log (u₁ / B))
    (h2 : α₂ * (A - u₂) = Real.log (u₂ / B)) :
    B = Real.exp ((α₁ * Real.log u₂ - α₂ * Real.log u₁ + α₁ * α₂ * (u₂ - u₁)) / (α₁ - α₂)) := by
  have h1' : α₁ * A + Real.log B = α₁ * u₁ + Real.log u₁ := by
    rw [Real.log_div hu₁.ne' hB.ne'] at h1
    linarith
  have h2' : α₂ * A + Real.log B = α₂ * u₂ + Real.log u₂ := by
    rw [Real.log_div hu₂.ne' hB.ne'] at h2
    linarith
  have hsub : α₁ - α₂ ≠ 0 := sub_ne_zero.mpr hα
  have hlogB : Real.log B =
      (α₁ * Real.log u₂ - α₂ * Real.log u₁ + α₁ * α₂ * (u₂ - u₁)) / (α₁ - α₂) := by
    rw [eq_div_iff hsub]
    have hm1 := congrArg (α₂ * ·) h1'
    have hm2 := congrArg (α₁ * ·) h2'
    linarith
  rw [← hlogB, Real.exp_log hB]

/-! ### Global 4-Rank Calculus Engine for `fLog S₀ K t = log (S₀ - K / t)` -/

/-- The collinearity curve `f(t) = log (S₀ - K / t)` governing `≥ 3` algebraic collapsed ranks. -/
noncomputable def fLog (S₀ K t : ℝ) : ℝ :=
  Real.log (S₀ - K / t)

/-- Exact first derivative `f'(t) = K / (t * (S₀ * t - K))`. -/
noncomputable def fLog' (S₀ K t : ℝ) : ℝ :=
  K / (t * (S₀ * t - K))

/-- Exact second derivative `f''(t) = -K * (2 * S₀ * t - K) / (t ^ 2 * (S₀ * t - K) ^ 2)`. -/
noncomputable def fLog'' (S₀ K t : ℝ) : ℝ :=
  -K * (2 * S₀ * t - K) / (t ^ 2 * (S₀ * t - K) ^ 2)

/-- Exact first derivative of `fLog S₀ K` at any `t ≠ 0` with `S₀ * t - K ≠ 0`. -/
theorem hasDerivAt_fLog {S₀ K t : ℝ} (ht : t ≠ 0) (hdom : S₀ * t - K ≠ 0) :
    HasDerivAt (fLog S₀ K) (fLog' S₀ K t) t := by
  have hsub_ne : S₀ - K / t ≠ 0 := by
    intro h
    apply hdom
    have h1 : S₀ - K / t = (S₀ * t - K) / t := by field_simp [ht]
    rw [h1, div_eq_zero_iff] at h
    exact h.resolve_right ht
  have hinv : HasDerivAt (fun x : ℝ => K / x) (-K / t ^ 2) t := by
    have h : HasDerivAt (fun x : ℝ => K * x⁻¹) (K * (-1 / t ^ 2)) t :=
      ((hasDerivAt_id t).inv ht).const_mul K
    have hfun : (fun x : ℝ => K * x⁻¹) = (fun x : ℝ => K / x) := by
      ext x
      exact (div_eq_mul_inv K x).symm
    have hval : K * (-1 / t ^ 2) = -K / t ^ 2 := by ring
    rwa [hfun, hval] at h
  have hinner : HasDerivAt (fun x : ℝ => S₀ - K / x) (K / t ^ 2) t := by
    have h : HasDerivAt (fun x : ℝ => S₀ - K / x) (-(-K / t ^ 2)) t :=
      hinv.const_sub S₀
    have hval : -(-K / t ^ 2) = K / t ^ 2 := by ring
    rwa [hval] at h
  have hlog := hinner.log hsub_ne
  have heq : (K / t ^ 2) / (S₀ - K / t) = fLog' S₀ K t := by
    unfold fLog'
    field_simp [ht, hdom, hsub_ne]
  rwa [heq] at hlog

/-- Exact second derivative of `fLog S₀ K` (first derivative of `fLog' S₀ K`). -/
theorem hasDerivAt_fLog_deriv {S₀ K t : ℝ} (ht : t ≠ 0) (hdom : S₀ * t - K ≠ 0) :
    HasDerivAt (fLog' S₀ K) (fLog'' S₀ K t) t := by
  have hden_ne : t * (S₀ * t - K) ≠ 0 := mul_ne_zero ht hdom
  have hlin : HasDerivAt (fun x : ℝ => S₀ * x - K) S₀ t := by
    have h : HasDerivAt (fun x : ℝ => S₀ * x - K) (S₀ * 1) t :=
      ((hasDerivAt_id t).const_mul S₀).sub_const K
    simpa [mul_one] using h
  have hden : HasDerivAt (fun x : ℝ => x * (S₀ * x - K)) (2 * S₀ * t - K) t := by
    have h : HasDerivAt (fun x : ℝ => x * (S₀ * x - K)) (1 * (S₀ * t - K) + t * S₀) t :=
      (hasDerivAt_id t).mul hlin
    convert h using 1
    ring
  have h : HasDerivAt (fun x : ℝ => K * (x * (S₀ * x - K))⁻¹)
      (K * (-(2 * S₀ * t - K) / (t * (S₀ * t - K)) ^ 2)) t :=
    (hden.inv hden_ne).const_mul K
  have hfun : (fun x : ℝ => K * (x * (S₀ * x - K))⁻¹) = fLog' S₀ K := by
    ext x
    simp [fLog', div_eq_mul_inv]
  rw [hfun] at h
  convert h using 1
  unfold fLog''
  ring

/-- Case 1 (`S₀ = 0`): `fLog'' 0 K t = 1 / t ^ 2 > 0` strictly convex on its domain. -/
theorem fLog''_eq_of_S0_zero {K t : ℝ} (hK : K ≠ 0) (ht : t ≠ 0) :
    fLog'' 0 K t = 1 / t ^ 2 := by
  unfold fLog''
  field_simp [hK, ht]
  ring

/-- Case 3 positive branch (`K > 0, S₀ > 0, t > K / S₀`): `fLog'' < 0` (strictly concave). -/
theorem fLog''_neg_of_pos {S₀ K t : ℝ} (hK : 0 < K) (hS₀ : 0 < S₀) (ht : K / S₀ < t) :
    fLog'' S₀ K t < 0 := by
  unfold fLog''
  have ht_pos : 0 < t := lt_trans (div_pos hK hS₀) ht
  have hdom : 0 < S₀ * t - K := by
    have h1 : K < S₀ * t := by
      have := (div_lt_iff₀ hS₀).mp ht
      linarith
    linarith
  have h2 : 0 < 2 * S₀ * t - K := by nlinarith
  have hnum : -K * (2 * S₀ * t - K) < 0 := by nlinarith
  have hden : 0 < t ^ 2 * (S₀ * t - K) ^ 2 := by positivity
  exact div_neg_of_neg_of_pos hnum hden

/-- Case 2 positive branch (`K < 0, S₀ ≥ 0, t > 0`): `fLog'' > 0` (strictly convex). -/
theorem fLog''_pos_of_neg_K {S₀ K t : ℝ} (hK : K < 0) (hS₀ : 0 ≤ S₀) (ht : 0 < t) :
    0 < fLog'' S₀ K t := by
  unfold fLog''
  have hdom : 0 < S₀ * t - K := by nlinarith
  have h2 : 0 < 2 * S₀ * t - K := by nlinarith
  have hnum : 0 < -K * (2 * S₀ * t - K) := by nlinarith
  have hden : 0 < t ^ 2 * (S₀ * t - K) ^ 2 := by positivity
  exact div_pos hnum hden

/-- Case 5 (`S₀ < 0, K > 0, t < 0`, `S₀ - K / t > 0`): **unique inflection point**
at `t = K / (2 * S₀)`. Note that for `t < 0`, the domain condition `0 < S₀ - K / t`
is equivalent to `S₀ * t - K < 0` (i.e., `K / S₀ < t < 0`). -/
theorem fLog''_eq_zero_iff {S₀ K t : ℝ}
    (hS₀ : S₀ < 0) (hK : 0 < K) (ht : t < 0) (hdom : 0 < S₀ - K / t) :
    fLog'' S₀ K t = 0 ↔ t = K / (2 * S₀) := by
  unfold fLog''
  have hdom_ne : S₀ * t - K ≠ 0 := by
    intro h
    have h1 : S₀ - K / t = (S₀ * t - K) / t := by field_simp [ht.ne]
    rw [h1, h, zero_div] at hdom
    exact lt_irrefl 0 hdom
  have hden : t ^ 2 * (S₀ * t - K) ^ 2 ≠ 0 :=
    mul_ne_zero (pow_ne_zero 2 ht.ne) (pow_ne_zero 2 hdom_ne)
  have h2S₀ : 2 * S₀ ≠ 0 := by linarith
  rw [div_eq_zero_iff]
  constructor
  · rintro (hnum | hden0)
    · have hlin : 2 * S₀ * t - K = 0 := by
        rcases mul_eq_zero.mp hnum with hnegK | hlin
        · linarith
        · exact hlin
      rw [eq_div_iff h2S₀]
      linarith
    · exact absurd hden0 hden
  · intro heq
    left
    have hlin : 2 * S₀ * t - K = 0 := by
      have h1 : t * (2 * S₀) = K := (eq_div_iff h2S₀).mp heq
      linarith
    rw [hlin, mul_zero]

/-- Case 5 left of inflection (`K / S₀ < t < K / (2 * S₀)`): strictly concave (`fLog'' < 0`). -/
theorem fLog''_neg_of_case5_lt {S₀ K t : ℝ}
    (hS₀ : S₀ < 0) (hK : 0 < K) (hleft : K / S₀ < t) (hright : t < K / (2 * S₀)) :
    fLog'' S₀ K t < 0 := by
  unfold fLog''
  have ht_neg : t < 0 := lt_trans hright (div_neg_of_pos_of_neg hK (by linarith))
  have hdom_neg : S₀ * t - K < 0 := by
    have h := mul_lt_mul_of_neg_left hleft hS₀
    rw [mul_div_cancel₀ K hS₀.ne] at h
    linarith
  have h2 : 0 < 2 * S₀ * t - K := by
    have h := mul_lt_mul_of_neg_left hright (show 2 * S₀ < 0 by linarith)
    rw [mul_div_cancel₀ K (show 2 * S₀ ≠ 0 by linarith)] at h
    linarith
  have hnum : -K * (2 * S₀ * t - K) < 0 := by nlinarith
  have hden : 0 < t ^ 2 * (S₀ * t - K) ^ 2 :=
    mul_pos (sq_pos_of_ne_zero ht_neg.ne) (sq_pos_of_ne_zero hdom_neg.ne)
  exact div_neg_of_neg_of_pos hnum hden

/-- Case 5 right of inflection (`K / (2 * S₀) < t < 0`): strictly convex (`fLog'' > 0`). -/
theorem fLog''_pos_of_case5_gt {S₀ K t : ℝ}
    (hS₀ : S₀ < 0) (hK : 0 < K) (hleft : K / (2 * S₀) < t) (ht : t < 0) :
    0 < fLog'' S₀ K t := by
  unfold fLog''
  have hdom_neg : S₀ * t - K < 0 := by
    have h1 : K / S₀ < K / (2 * S₀) := by
      have hpos : 0 < K / (2 * S₀) - K / S₀ := by
        have : K / (2 * S₀) - K / S₀ = -K / (2 * S₀) := by
          field_simp [hS₀.ne]
          ring
        rw [this]
        exact div_pos_of_neg_of_neg (by linarith) (by linarith)
      linarith
    have hlt : K / S₀ < t := lt_trans h1 hleft
    have h := mul_lt_mul_of_neg_left hlt hS₀
    rw [mul_div_cancel₀ K hS₀.ne] at h
    linarith
  have h2 : 2 * S₀ * t - K < 0 := by
    have h := mul_lt_mul_of_neg_left hleft (show 2 * S₀ < 0 by linarith)
    rw [mul_div_cancel₀ K (show 2 * S₀ ≠ 0 by linarith)] at h
    linarith
  have hnum : 0 < -K * (2 * S₀ * t - K) := by nlinarith
  have hden : 0 < t ^ 2 * (S₀ * t - K) ^ 2 :=
    mul_pos (sq_pos_of_ne_zero ht.ne) (sq_pos_of_ne_zero hdom_neg.ne)
  exact div_pos hnum hden

/-! ### 3-Point and 4-Point Rolle Collinearity Obstructions -/

/-- Rolle's theorem applied twice: three ordered roots of `h` in `(a, b)` yield a root of `h''`. -/
theorem exists_second_deriv_eq_zero_of_three_roots {h h' h'' : ℝ → ℝ} {a b x₁ x₂ x₃ : ℝ}
    (hd1 : ∀ t ∈ Ioo a b, HasDerivAt h (h' t) t)
    (hd2 : ∀ t ∈ Ioo a b, HasDerivAt h' (h'' t) t)
    (hx₁ : a < x₁) (h12 : x₁ < x₂) (h23 : x₂ < x₃) (hx₃ : x₃ < b)
    (hz₁ : h x₁ = 0) (hz₂ : h x₂ = 0) (hz₃ : h x₃ = 0) :
    ∃ ξ ∈ Ioo a b, h'' ξ = 0 := by
  have hcont_h : ∀ u v : ℝ, a < u → v < b → ContinuousOn h (Icc u v) := by
    intro u v hu hv t ht
    exact (hd1 t ⟨lt_of_lt_of_le hu ht.1, lt_of_le_of_lt ht.2 hv⟩).continuousAt.continuousWithinAt
  have hcont_h' : ∀ u v : ℝ, a < u → v < b → ContinuousOn h' (Icc u v) := by
    intro u v hu hv t ht
    exact (hd2 t ⟨lt_of_lt_of_le hu ht.1, lt_of_le_of_lt ht.2 hv⟩).continuousAt.continuousWithinAt
  obtain ⟨c₁, hc₁, h'c₁⟩ := exists_hasDerivAt_eq_zero h12
    (hcont_h x₁ x₂ hx₁ (lt_trans h23 hx₃)) (by rw [hz₁, hz₂])
    (fun t ht => hd1 t ⟨lt_trans hx₁ ht.1, lt_trans ht.2 (lt_trans h23 hx₃)⟩)
  obtain ⟨c₂, hc₂, h'c₂⟩ := exists_hasDerivAt_eq_zero h23
    (hcont_h x₂ x₃ (lt_trans hx₁ h12) hx₃) (by rw [hz₂, hz₃])
    (fun t ht => hd1 t ⟨lt_trans (lt_trans hx₁ h12) ht.1, lt_trans ht.2 hx₃⟩)
  have hc12 : c₁ < c₂ := lt_trans hc₁.2 hc₂.1
  have hc₁a : a < c₁ := lt_trans hx₁ hc₁.1
  have hc₂b : c₂ < b := lt_trans hc₂.2 hx₃
  obtain ⟨ξ, hξ, h''ξ⟩ := exists_hasDerivAt_eq_zero hc12
    (hcont_h' c₁ c₂ hc₁a hc₂b) (by rw [h'c₁, h'c₂])
    (fun t ht => hd2 t ⟨lt_trans hc₁a ht.1, lt_trans ht.2 hc₂b⟩)
  exact ⟨ξ, ⟨lt_trans hc₁a hξ.1, lt_trans hξ.2 hc₂b⟩, h''ξ⟩

/-- Rolle's theorem applied twice to four ordered roots of `h` in `(a, b)` yields
**two distinct** roots `ξ₁ < ξ₂` of `h''` in `(a, b)`. -/
theorem exists_two_second_deriv_eq_zero_of_four_roots {h h' h'' : ℝ → ℝ}
    {a b x₁ x₂ x₃ x₄ : ℝ}
    (hd1 : ∀ t ∈ Ioo a b, HasDerivAt h (h' t) t)
    (hd2 : ∀ t ∈ Ioo a b, HasDerivAt h' (h'' t) t)
    (hx₁ : a < x₁) (h12 : x₁ < x₂) (h23 : x₂ < x₃) (h34 : x₃ < x₄) (hx₄ : x₄ < b)
    (hz₁ : h x₁ = 0) (hz₂ : h x₂ = 0) (hz₃ : h x₃ = 0) (hz₄ : h x₄ = 0) :
    ∃ ξ₁ ∈ Ioo a b, ∃ ξ₂ ∈ Ioo a b, ξ₁ < ξ₂ ∧ h'' ξ₁ = 0 ∧ h'' ξ₂ = 0 := by
  have hcont_h : ∀ u v : ℝ, a < u → v < b → ContinuousOn h (Icc u v) := by
    intro u v hu hv t ht
    exact (hd1 t ⟨lt_of_lt_of_le hu ht.1, lt_of_le_of_lt ht.2 hv⟩).continuousAt.continuousWithinAt
  have hcont_h' : ∀ u v : ℝ, a < u → v < b → ContinuousOn h' (Icc u v) := by
    intro u v hu hv t ht
    exact (hd2 t ⟨lt_of_lt_of_le hu ht.1, lt_of_le_of_lt ht.2 hv⟩).continuousAt.continuousWithinAt
  obtain ⟨c₁, hc₁, h'c₁⟩ := exists_hasDerivAt_eq_zero h12
    (hcont_h x₁ x₂ hx₁ (lt_trans h23 (lt_trans h34 hx₄))) (by rw [hz₁, hz₂])
    (fun t ht => hd1 t ⟨lt_trans hx₁ ht.1, lt_trans ht.2 (lt_trans h23 (lt_trans h34 hx₄))⟩)
  obtain ⟨c₂, hc₂, h'c₂⟩ := exists_hasDerivAt_eq_zero h23
    (hcont_h x₂ x₃ (lt_trans hx₁ h12) (lt_trans h34 hx₄)) (by rw [hz₂, hz₃])
    (fun t ht => hd1 t ⟨lt_trans (lt_trans hx₁ h12) ht.1, lt_trans ht.2 (lt_trans h34 hx₄)⟩)
  obtain ⟨c₃, hc₃, h'c₃⟩ := exists_hasDerivAt_eq_zero h34
    (hcont_h x₃ x₄ (lt_trans hx₁ (lt_trans h12 h23)) hx₄) (by rw [hz₃, hz₄])
    (fun t ht => hd1 t ⟨lt_trans (lt_trans hx₁ (lt_trans h12 h23)) ht.1, lt_trans ht.2 hx₄⟩)
  have hc12 : c₁ < c₂ := lt_trans hc₁.2 hc₂.1
  have hc23 : c₂ < c₃ := lt_trans hc₂.2 hc₃.1
  have hc₁a : a < c₁ := lt_trans hx₁ hc₁.1
  have hc₂a : a < c₂ := lt_trans hc₁a hc12
  have hc₃b : c₃ < b := lt_trans hc₃.2 hx₄
  have hc₂b : c₂ < b := lt_trans hc23 hc₃b
  obtain ⟨ξ₁, hξ₁, h''ξ₁⟩ := exists_hasDerivAt_eq_zero hc12
    (hcont_h' c₁ c₂ hc₁a hc₂b) (by rw [h'c₁, h'c₂])
    (fun t ht => hd2 t ⟨lt_trans hc₁a ht.1, lt_trans ht.2 hc₂b⟩)
  obtain ⟨ξ₂, hξ₂, h''ξ₂⟩ := exists_hasDerivAt_eq_zero hc23
    (hcont_h' c₂ c₃ hc₂a hc₃b) (by rw [h'c₂, h'c₃])
    (fun t ht => hd2 t ⟨lt_trans hc₂a ht.1, lt_trans ht.2 hc₃b⟩)
  exact ⟨ξ₁, ⟨lt_trans hc₁a hξ₁.1, lt_trans hξ₁.2 hc₂b⟩,
    ξ₂, ⟨lt_trans hc₂a hξ₂.1, lt_trans hξ₂.2 hc₃b⟩,
    lt_trans hξ₁.2 hξ₂.1, h''ξ₁, h''ξ₂⟩

/-- **3-Point Rolle Collinearity Obstruction:** If `g''` never vanishes on `(a, b)`,
then `g` cannot agree with any affine line `m * t + c` at three distinct ordered points in `(a, b)`. -/
theorem not_three_collinear_of_deriv2_ne_zero {g g' g'' : ℝ → ℝ}
    {a b x₁ x₂ x₃ m c : ℝ}
    (hd1 : ∀ t ∈ Ioo a b, HasDerivAt g (g' t) t)
    (hd2 : ∀ t ∈ Ioo a b, HasDerivAt g' (g'' t) t)
    (hne : ∀ t ∈ Ioo a b, g'' t ≠ 0)
    (hx₁ : a < x₁) (h12 : x₁ < x₂) (h23 : x₂ < x₃) (hx₃ : x₃ < b) :
    ¬ (g x₁ = m * x₁ + c ∧ g x₂ = m * x₂ + c ∧ g x₃ = m * x₃ + c) := by
  rintro ⟨he₁, he₂, he₃⟩
  let h : ℝ → ℝ := fun t => g t - (m * t + c)
  let h' : ℝ → ℝ := fun t => g' t - m
  have hh1 : ∀ t ∈ Ioo a b, HasDerivAt h (h' t) t := by
    intro t ht
    have hlin : HasDerivAt (fun x : ℝ => m * x + c) m t := by
      simpa [mul_one] using ((hasDerivAt_id t).const_mul m).add_const c
    exact (hd1 t ht).sub hlin
  have hh2 : ∀ t ∈ Ioo a b, HasDerivAt h' (g'' t) t := by
    intro t ht
    exact (hd2 t ht).sub_const m
  obtain ⟨ξ, hξ, h''ξ⟩ := exists_second_deriv_eq_zero_of_three_roots hh1 hh2
    hx₁ h12 h23 hx₃ (sub_eq_zero.mpr he₁) (sub_eq_zero.mpr he₂) (sub_eq_zero.mpr he₃)
  exact hne ξ hξ h''ξ

/-- **4-Point Rolle Collinearity Obstruction:** If `g''` has at most one root on `(a, b)`,
then `g` cannot agree with any affine line `m * t + c` at four distinct ordered points in `(a, b)`. -/
theorem not_four_collinear_of_deriv2_unique_root {g g' g'' : ℝ → ℝ}
    {a b x₁ x₂ x₃ x₄ m c : ℝ}
    (hd1 : ∀ t ∈ Ioo a b, HasDerivAt g (g' t) t)
    (hd2 : ∀ t ∈ Ioo a b, HasDerivAt g' (g'' t) t)
    (huniq : ∀ t₁ ∈ Ioo a b, ∀ t₂ ∈ Ioo a b, g'' t₁ = 0 → g'' t₂ = 0 → t₁ = t₂)
    (hx₁ : a < x₁) (h12 : x₁ < x₂) (h23 : x₂ < x₃) (h34 : x₃ < x₄) (hx₄ : x₄ < b) :
    ¬ (g x₁ = m * x₁ + c ∧ g x₂ = m * x₂ + c ∧ g x₃ = m * x₃ + c ∧ g x₄ = m * x₄ + c) := by
  rintro ⟨he₁, he₂, he₃, he₄⟩
  let h : ℝ → ℝ := fun t => g t - (m * t + c)
  let h' : ℝ → ℝ := fun t => g' t - m
  have hh1 : ∀ t ∈ Ioo a b, HasDerivAt h (h' t) t := by
    intro t ht
    have hlin : HasDerivAt (fun x : ℝ => m * x + c) m t := by
      simpa [mul_one] using ((hasDerivAt_id t).const_mul m).add_const c
    exact (hd1 t ht).sub hlin
  have hh2 : ∀ t ∈ Ioo a b, HasDerivAt h' (g'' t) t := by
    intro t ht
    exact (hd2 t ht).sub_const m
  obtain ⟨ξ₁, hξ₁, ξ₂, hξ₂, hlt, hz₁, hz₂⟩ :=
    exists_two_second_deriv_eq_zero_of_four_roots hh1 hh2
      hx₁ h12 h23 h34 hx₄
      (sub_eq_zero.mpr he₁) (sub_eq_zero.mpr he₂) (sub_eq_zero.mpr he₃) (sub_eq_zero.mpr he₄)
  exact hlt.ne (huniq ξ₁ hξ₁ ξ₂ hξ₂ hz₁ hz₂)

/-- Specialization to `fLog` (Case 3 positive branch): no 3 collinear points on `(K / S₀, ∞)`. -/
theorem fLog_not_three_collinear_of_pos {S₀ K x₁ x₂ x₃ m c : ℝ}
    (hK : 0 < K) (hS₀ : 0 < S₀) (hx₁ : K / S₀ < x₁) (h12 : x₁ < x₂) (h23 : x₂ < x₃) :
    ¬ (fLog S₀ K x₁ = m * x₁ + c ∧ fLog S₀ K x₂ = m * x₂ + c ∧ fLog S₀ K x₃ = m * x₃ + c) := by
  refine not_three_collinear_of_deriv2_ne_zero
    (g' := fLog' S₀ K) (g'' := fLog'' S₀ K) (a := K / S₀) (b := x₃ + 1) ?_ ?_ ?_
    hx₁ h12 h23 (by linarith)
  · intro t ht
    have ht_pos : 0 < t := lt_trans (div_pos hK hS₀) ht.1
    have hdom : S₀ * t - K ≠ 0 := by
      have h1 : K < S₀ * t := by
        have := (div_lt_iff₀ hS₀).mp ht.1
        linarith
      linarith
    exact hasDerivAt_fLog ht_pos.ne' hdom
  · intro t ht
    have ht_pos : 0 < t := lt_trans (div_pos hK hS₀) ht.1
    have hdom : S₀ * t - K ≠ 0 := by
      have h1 : K < S₀ * t := by
        have := (div_lt_iff₀ hS₀).mp ht.1
        linarith
      linarith
    exact hasDerivAt_fLog_deriv ht_pos.ne' hdom
  · intro t ht
    exact (fLog''_neg_of_pos hK hS₀ ht.1).ne

/-- Specialization to `fLog` (Case 2 positive branch): no 3 collinear points on `(0, ∞)`. -/
theorem fLog_not_three_collinear_of_neg_K {S₀ K x₁ x₂ x₃ m c : ℝ}
    (hK : K < 0) (hS₀ : 0 ≤ S₀) (hx₁ : 0 < x₁) (h12 : x₁ < x₂) (h23 : x₂ < x₃) :
    ¬ (fLog S₀ K x₁ = m * x₁ + c ∧ fLog S₀ K x₂ = m * x₂ + c ∧ fLog S₀ K x₃ = m * x₃ + c) := by
  refine not_three_collinear_of_deriv2_ne_zero
    (g' := fLog' S₀ K) (g'' := fLog'' S₀ K) (a := 0) (b := x₃ + 1) ?_ ?_ ?_
    hx₁ h12 h23 (by linarith)
  · intro t ht
    exact hasDerivAt_fLog ht.1.ne' (by nlinarith [ht.1])
  · intro t ht
    exact hasDerivAt_fLog_deriv ht.1.ne' (by nlinarith [ht.1])
  · intro t ht
    exact (fLog''_pos_of_neg_K hK hS₀ ht.1).ne'

/-- **Global 4-Rank Impossibility Engine (Case 5, `S₀ < 0, K > 0`):**
On its entire domain `(K / S₀, 0)`, `fLog S₀ K` has a unique inflection point `K / (2 * S₀)`
and therefore **cannot** agree with any affine line `m * t + c` at 4 distinct ordered points! -/
theorem fLog_not_four_collinear_case5 {S₀ K x₁ x₂ x₃ x₄ m c : ℝ}
    (hS₀ : S₀ < 0) (hK : 0 < K)
    (hx₁ : K / S₀ < x₁) (h12 : x₁ < x₂) (h23 : x₂ < x₃) (h34 : x₃ < x₄) (hx₄ : x₄ < 0) :
    ¬ (fLog S₀ K x₁ = m * x₁ + c ∧ fLog S₀ K x₂ = m * x₂ + c ∧
       fLog S₀ K x₃ = m * x₃ + c ∧ fLog S₀ K x₄ = m * x₄ + c) := by
  have hneg_of_mem : ∀ t ∈ Ioo (K / S₀) 0, S₀ * t - K < 0 := by
    intro t ht
    have h := mul_lt_mul_of_neg_left ht.1 hS₀
    rw [mul_div_cancel₀ K hS₀.ne] at h
    linarith
  have hdom_of_mem : ∀ t ∈ Ioo (K / S₀) 0, 0 < S₀ - K / t := by
    intro t ht
    have h1 : S₀ - K / t = (S₀ * t - K) / t := by field_simp [ht.2.ne]
    rw [h1]
    exact div_pos_of_neg_of_neg (hneg_of_mem t ht) ht.2
  refine not_four_collinear_of_deriv2_unique_root
    (g' := fLog' S₀ K) (g'' := fLog'' S₀ K) (a := K / S₀) (b := 0) ?_ ?_ ?_
    hx₁ h12 h23 h34 hx₄
  · intro t ht
    exact hasDerivAt_fLog ht.2.ne (hneg_of_mem t ht).ne
  · intro t ht
    exact hasDerivAt_fLog_deriv ht.2.ne (hneg_of_mem t ht).ne
  · intro t₁ ht₁ t₂ ht₂ hz₁ hz₂
    have h1 := (fLog''_eq_zero_iff hS₀ hK ht₁.2 (hdom_of_mem t₁ ht₁)).mp hz₁
    have h2 := (fLog''_eq_zero_iff hS₀ hK ht₂.2 (hdom_of_mem t₂ ht₂)).mp hz₂
    exact h1.trans h2.symm

/-! ### Exact 3-Rank Integer-Output Sharpness Witness -/

/-- **Universal 3-Rank Parametric `ln 3`-Cancellation Family (`transcendental_operations_forcing_5d.md`
Thm. I.2(4)):** For any `ε > 0`, `lam > 0`, setting `P = (log 3 - lam * ε) / ε` and
`V = 9 * lam * exp (-4 * lam * ε)`, ALL THREE Strip-1 collapsed-rank equations hold identically
at `α = (-3ε, -2ε, -ε)` with geometric outputs `u = (lam / 3, lam, 3 * lam)`. -/
theorem three_rank_parametric_witness {ε lam : ℝ} (hε : 0 < ε) (hlam : 0 < lam) :
    let P := (Real.log 3 - lam * ε) / ε
    let V := 9 * lam * Real.exp (-4 * lam * ε)
    (-3 * ε) * (P - lam / 3) = Real.log ((lam / 3) / V) ∧
    (-2 * ε) * (P - lam) = Real.log (lam / V) ∧
    (-ε) * (P - 3 * lam) = Real.log ((3 * lam) / V) := by
  intro P V
  have hVpos : 0 < V := by
    dsimp [V]
    positivity
  have hlogV : Real.log V = 2 * Real.log 3 + Real.log lam - 4 * lam * ε := by
    dsimp [V]
    rw [Real.log_mul (by positivity) (Real.exp_pos _).ne',
      Real.log_mul (by norm_num) hlam.ne', Real.log_exp]
    have h9 : Real.log (9 : ℝ) = 2 * Real.log 3 := by
      have : (9 : ℝ) = (3 : ℝ) ^ (2 : ℕ) := by norm_num
      rw [this, Real.log_pow]
      push_cast
      rfl
    linarith
  refine ⟨?_, ?_, ?_⟩
  · rw [Real.log_div (by positivity) hVpos.ne', Real.log_div hlam.ne' (by norm_num), hlogV]
    dsimp [P]
    field_simp [hε.ne']
    ring
  · rw [Real.log_div hlam.ne' hVpos.ne', hlogV]
    dsimp [P]
    field_simp [hε.ne']
    ring
  · rw [Real.log_div (by positivity) hVpos.ne', Real.log_mul (by norm_num) hlam.ne', hlogV]
    dsimp [P]
    field_simp [hε.ne']
    ring

/-- **Witness A (`u = (1, 3, 9)` at collapsed ranks `r = (17/7, 9/4, 19/9)`, i.e.
`α = (-3/10, -1/5, -1/10)`):**
For the closed-form pair `A = 10 * log 3 - 3 > 0`, `B = 27 * exp (-6 / 5) > 0`,
ALL THREE Strip-1 equations `α_j * (A - u_j) = log (u_j / B)` hold **EXACTLY**! -/
theorem three_rank_witness_1_3_9 :
    let A : ℝ := 10 * Real.log 3 - 3
    let B : ℝ := 27 * Real.exp (-6 / 5)
    0 < A ∧ 0 < B ∧
    ((2 - (17 / 7 : ℝ)) / ((17 / 7 : ℝ) - 1) = -3 / 10) ∧
    ((2 - (9 / 4 : ℝ)) / ((9 / 4 : ℝ) - 1) = -1 / 5) ∧
    ((2 - (19 / 9 : ℝ)) / ((19 / 9 : ℝ) - 1) = -1 / 10) ∧
    ((-3 / 10 : ℝ) * (A - 1) = Real.log (1 / B)) ∧
    ((-1 / 5 : ℝ) * (A - 3) = Real.log (3 / B)) ∧
    ((-1 / 10 : ℝ) * (A - 9) = Real.log (9 / B)) := by
  intro A B
  have hlog3 : 1 < Real.log 3 := by
    have hexp : Real.exp 1 < 3 := lt_trans Real.exp_one_lt_d9 (by norm_num)
    calc (1 : ℝ) = Real.log (Real.exp 1) := (Real.log_exp 1).symm
      _ < Real.log 3 := Real.log_lt_log (Real.exp_pos 1) hexp
  have hApos : 0 < A := by dsimp [A]; linarith
  have hBpos : 0 < B := by dsimp [B]; positivity
  have hparam := three_rank_parametric_witness (ε := (1 / 10 : ℝ)) (lam := 3)
    (by norm_num) (by norm_num)
  have hP : (Real.log 3 - 3 * (1 / 10 : ℝ)) / (1 / 10 : ℝ) = A := by dsimp [A]; ring
  have hV : 9 * (3 : ℝ) * Real.exp (-4 * 3 * (1 / 10 : ℝ)) = B := by
    dsimp [B]
    have h1 : (-4 * 3 * (1 / 10 : ℝ)) = -6 / 5 := by norm_num
    rw [h1]
    ring
  rw [hP, hV] at hparam
  refine ⟨hApos, hBpos, by norm_num, by norm_num, by norm_num, ?_, ?_, ?_⟩
  · convert hparam.1 using 2 <;> norm_num
  · convert hparam.2.1 using 2; norm_num
  · convert hparam.2.2 using 2 <;> norm_num

/-! ## Part 2 — Schanuel Predimension, Strong-Six Matrix Rank Criterion,
    & Exact Dirichlet `π^π` Log-Elimination -/

/-- Kirby–Zilber Schanuel predimension `δ = trdeg - ldim`. -/
def schanuelPredim (trdeg ldim : ℤ) : ℤ :=
  trdeg - ldim

/-- **3-Point Schanuel Dichotomy:** Any configuration of `ldim ≤ 3` elements with negative
predimension `δ < 0` refutes the 3-point Schanuel inequality `∀ t l, l ≤ 3 → δ(t, l) ≥ 0`. -/
theorem sch3_rules_out_deficit {trdeg ldim : ℤ}
    (hl : ldim ≤ 3) (hneg : schanuelPredim trdeg ldim < 0) :
    ¬ (∀ t l : ℤ, l ≤ 3 → 0 ≤ schanuelPredim t l) := by
  intro hsch
  have hge := hsch trdeg ldim hl
  omega

/-- **Exact `2 × 3` Rank-1 Ratio-Intersection Criterion (`disjunction_independence_models_5d.md`
Lemma I.1 backbone):** Over any field `K` with `a₁ ≠ 0`, all three `2 × 2` minors of
`[[a₁, a₂, a₃], [b₁, b₂, b₃]]` vanish if and only if the second row is a scalar multiple `η`
of the first row (with `η = b₁ / a₁`), directly reducing Roy's Strong Six condition to
`dim (L̃ ∩ η⁻¹ L̃) ≤ 2`. -/
theorem matrix2x3_rank_one_iff_ratio {K : Type*} [Field K]
    {a₁ a₂ a₃ b₁ b₂ b₃ : K} (ha₁ : a₁ ≠ 0) :
    (a₁ * b₂ = a₂ * b₁ ∧ a₁ * b₃ = a₃ * b₁ ∧ a₂ * b₃ = a₃ * b₂) ↔
      ∃ η : K, b₁ = η * a₁ ∧ b₂ = η * a₂ ∧ b₃ = η * a₃ := by
  constructor
  · rintro ⟨h12, h13, _⟩
    refine ⟨b₁ / a₁, ?_, ?_, ?_⟩
    · exact (div_mul_cancel₀ b₁ ha₁).symm
    · rw [div_mul_eq_mul_div, eq_div_iff ha₁]
      linear_combination h12
    · rw [div_mul_eq_mul_div, eq_div_iff ha₁]
      linear_combination h13
  · rintro ⟨η, hb₁, hb₂, hb₃⟩
    rw [hb₁, hb₂, hb₃]
    exact ⟨by ring, by ring, by ring⟩

/-- Companion `2 × 2` Rank-1 Ratio-Intersection Criterion (Strong Four Exponentials backbone). -/
theorem matrix2x2_rank_one_iff_ratio {K : Type*} [Field K]
    {a₁ a₂ b₁ b₂ : K} (ha₁ : a₁ ≠ 0) :
    a₁ * b₂ = a₂ * b₁ ↔ ∃ η : K, b₁ = η * a₁ ∧ b₂ = η * a₂ := by
  constructor
  · intro h12
    refine ⟨b₁ / a₁, (div_mul_cancel₀ b₁ ha₁).symm, ?_⟩
    rw [div_mul_eq_mul_div, eq_div_iff ha₁]
    linear_combination h12
  · rintro ⟨η, hb₁, hb₂⟩
    rw [hb₁, hb₂]
    ring

/-- **Exact Dirichlet Mod-4 (`L(1, χ₄) = π/4`) Self-Power Log-Elimination Identity
(`arithmetic_elliptic_pi_synthesis_5d.md` Thm. II.2 eq. 2.12):**
For any `p > 0` with `L4 = p / 4`,
`p * log 2 = (1 / 2) * (p * log p) - 2 * (L4 * log L4)`. -/
theorem dirichlet_log2_elim {p : ℝ} (hp : 0 < p) :
    let L4 := p / 4
    p * Real.log 2 = (1 / 2) * (p * Real.log p) - 2 * (L4 * Real.log L4) := by
  intro L4
  have hlog4 : Real.log (4 : ℝ) = 2 * Real.log 2 := by
    have : (4 : ℝ) = (2 : ℝ) ^ (2 : ℕ) := by norm_num
    rw [this, Real.log_pow]
    push_cast
    rfl
  dsimp [L4]
  rw [Real.log_div hp.ne' (by norm_num), hlog4]
  ring

/-- **Exact Dirichlet Mod-3 (`L(1, χ_{-3}) = π / (3√3)`) Self-Power Log-Elimination Identity
(`arithmetic_elliptic_pi_synthesis_5d.md` Thm. II.2 eq. 2.13):**
For any `p > 0` with `L3 = p / (3 * √3)`,
`p * log 3 = (2 / 3) * (p * log p) - 2 * √3 * (L3 * log L3)`. -/
theorem dirichlet_log3_elim {p : ℝ} (hp : 0 < p) :
    let L3 := p / (3 * Real.sqrt 3)
    p * Real.log 3 =
      (2 / 3) * (p * Real.log p) - 2 * Real.sqrt 3 * (L3 * Real.log L3) := by
  intro L3
  have hsq3_pos : 0 < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
  have hden_ne : 3 * Real.sqrt 3 ≠ 0 := by positivity
  have hlog_den : Real.log (3 * Real.sqrt 3) = (3 / 2) * Real.log 3 := by
    rw [Real.log_mul (by norm_num) hsq3_pos.ne', Real.log_sqrt (by norm_num)]
    ring
  dsimp [L3]
  rw [Real.log_div hp.ne' hden_ne, hlog_den]
  field_simp [hsq3_pos.ne']
  ring

/-- Specialization of `dirichlet_log2_elim` to `Real.pi`. -/
theorem dirichlet_pi_log2_elim :
    let L4 := Real.pi / 4
    Real.pi * Real.log 2 =
      (1 / 2) * (Real.pi * Real.log Real.pi) - 2 * (L4 * Real.log L4) :=
  dirichlet_log2_elim Real.pi_pos

/-- Specialization of `dirichlet_log3_elim` to `Real.pi`. -/
theorem dirichlet_pi_log3_elim :
    let L3 := Real.pi / (3 * Real.sqrt 3)
    Real.pi * Real.log 3 =
      (2 / 3) * (Real.pi * Real.log Real.pi) - 2 * Real.sqrt 3 * (L3 * Real.log L3) :=
  dirichlet_log3_elim Real.pi_pos

/-! ## Part 3 — Generalized Complex Algebra `𝔸_κ = ℝ[j]/(j² = κ)`
    & Frozen-Real `(2, 2)` Dual Drift -/

/-- The 1-parameter generalized complex algebra `𝔸_κ = ℝ[j] / (j² = κ)` unifying:
- `κ = -1`: Complex numbers `ℂ` (`j² = -1`)
- `κ = 0`: Dual numbers `𝔻` (`j² = 0`)
- `κ = +1`: Split-complex numbers `ℝ ⊕ ℝ` (`j² = +1`) -/
@[ext]
structure GenComplex (κ : ℝ) where
  /-- Real part. -/
  re : ℝ
  /-- Generalized imaginary (`j`) part. -/
  im : ℝ

namespace GenComplex

variable {κ : ℝ}

instance : Zero (GenComplex κ) := ⟨⟨0, 0⟩⟩
instance : One (GenComplex κ) := ⟨⟨1, 0⟩⟩
instance : Add (GenComplex κ) := ⟨fun z w => ⟨z.re + w.re, z.im + w.im⟩⟩
instance : Neg (GenComplex κ) := ⟨fun z => ⟨-z.re, -z.im⟩⟩
instance : Sub (GenComplex κ) := ⟨fun z w => ⟨z.re - w.re, z.im - w.im⟩⟩
instance : Mul (GenComplex κ) :=
  ⟨fun z w => ⟨z.re * w.re + κ * z.im * w.im, z.re * w.im + z.im * w.re⟩⟩

@[simp] theorem zero_re : (0 : GenComplex κ).re = 0 := rfl
@[simp] theorem zero_im : (0 : GenComplex κ).im = 0 := rfl
@[simp] theorem one_re : (1 : GenComplex κ).re = 1 := rfl
@[simp] theorem one_im : (1 : GenComplex κ).im = 0 := rfl
@[simp] theorem add_re (z w : GenComplex κ) : (z + w).re = z.re + w.re := rfl
@[simp] theorem add_im (z w : GenComplex κ) : (z + w).im = z.im + w.im := rfl
@[simp] theorem neg_re (z : GenComplex κ) : (-z).re = -z.re := rfl
@[simp] theorem neg_im (z : GenComplex κ) : (-z).im = -z.im := rfl
@[simp] theorem sub_re (z w : GenComplex κ) : (z - w).re = z.re - w.re := rfl
@[simp] theorem sub_im (z w : GenComplex κ) : (z - w).im = z.im - w.im := rfl
@[simp] theorem mul_re (z w : GenComplex κ) :
    (z * w).re = z.re * w.re + κ * z.im * w.im := rfl
@[simp] theorem mul_im (z w : GenComplex κ) :
    (z * w).im = z.re * w.im + z.im * w.re := rfl

instance (κ : ℝ) : CommRing (GenComplex κ) where
  add_assoc a b c := by ext <;> simp <;> ring
  zero_add a := by ext <;> simp
  add_zero a := by ext <;> simp
  nsmul := nsmulRec
  add_comm a b := by ext <;> simp <;> ring
  left_distrib a b c := by ext <;> simp <;> ring
  right_distrib a b c := by ext <;> simp <;> ring
  zero_mul a := by ext <;> simp
  mul_zero a := by ext <;> simp
  mul_assoc a b c := by ext <;> simp <;> ring
  one_mul a := by ext <;> simp
  mul_one a := by ext <;> simp
  sub_eq_add_neg a b := by ext <;> simp [sub_eq_add_neg]
  zsmul := zsmulRec
  neg_add_cancel a := by ext <;> simp
  mul_comm a b := by ext <;> simp <;> ring

/-- Canonical generator `j ∈ 𝔸_κ` satisfying `j² = κ`. -/
def j (κ : ℝ) : GenComplex κ := ⟨0, 1⟩

/-- Algebra conjugation `conj (x + j y) = x - j y`. -/
def conj (z : GenComplex κ) : GenComplex κ := ⟨z.re, -z.im⟩

/-- Quadratic norm `N_κ(x + j y) = x² - κ y²`. -/
def normSq (z : GenComplex κ) : ℝ := z.re ^ 2 - κ * z.im ^ 2

@[simp] theorem j_re (κ : ℝ) : (j κ).re = 0 := rfl
@[simp] theorem j_im (κ : ℝ) : (j κ).im = 1 := rfl
@[simp] theorem conj_re (z : GenComplex κ) : (conj z).re = z.re := rfl
@[simp] theorem conj_im (z : GenComplex κ) : (conj z).im = -z.im := rfl

/-- Universal defining relation `j * j = ⟨κ, 0⟩`. -/
theorem j_sq (κ : ℝ) : j κ * j κ = ⟨κ, 0⟩ := by
  ext <;> simp [j]

/-- Conjugation is multiplicative: `conj (z * w) = conj z * conj w`. -/
theorem conj_mul (z w : GenComplex κ) : conj (z * w) = conj z * conj w := by
  ext <;> simp only [conj_re, conj_im, mul_re, mul_im] <;> ring

/-- Norm-conjugate identity: `z * conj z = ⟨normSq z, 0⟩`. -/
theorem mul_conj (z : GenComplex κ) : z * conj z = ⟨normSq z, 0⟩ := by
  ext <;> simp only [conj_re, conj_im, mul_re, mul_im, normSq] <;> ring

/-- Multiplicativity of the quadratic norm `N_κ(z * w) = N_κ(z) * N_κ(w)` for all `κ ∈ ℝ`. -/
theorem normSq_mul (z w : GenComplex κ) : normSq (z * w) = normSq z * normSq w := by
  simp only [normSq, mul_re, mul_im]
  ring

/-- Specialization 1 (`κ = -1`): Complex numbers `ℂ`, where `j² = -1`. -/
theorem j_sq_complex : j (-1) * j (-1) = (-1 : GenComplex (-1)) := by
  ext <;> simp [j]

/-- Specialization 2 (`κ = 0`): Dual numbers `𝔻`, where `j² = 0` (nilpotent). -/
theorem j_sq_dual : j 0 * j 0 = (0 : GenComplex 0) := by
  ext <;> simp [j]

/-- Specialization 3 (`κ = +1`): Split-complex numbers `ℝ ⊕ ℝ`, where `j² = +1`. -/
theorem j_sq_split : j 1 * j 1 = (1 : GenComplex 1) := by
  ext <;> simp [j]

/-- Positive split-complex idempotent `e₊ = (1 + j) / 2 ∈ 𝔸_{+1}`. -/
noncomputable def ePlus : GenComplex 1 := ⟨1 / 2, 1 / 2⟩

/-- Negative split-complex idempotent `e₋ = (1 - j) / 2 ∈ 𝔸_{+1}`. -/
noncomputable def eMinus : GenComplex 1 := ⟨1 / 2, -1 / 2⟩

theorem ePlus_eq : ePlus = ⟨1 / 2, 0⟩ * (1 + j 1) := by
  ext <;> simp [ePlus, j]

theorem eMinus_eq : eMinus = ⟨1 / 2, 0⟩ * (1 - j 1) := by
  ext
  · simp [eMinus, j]
  · simp [eMinus, j]; ring

theorem ePlus_mul_ePlus : ePlus * ePlus = ePlus := by
  ext <;> simp [ePlus] <;> norm_num

theorem eMinus_mul_eMinus : eMinus * eMinus = eMinus := by
  ext <;> simp [eMinus] <;> norm_num

theorem ePlus_mul_eMinus : ePlus * eMinus = 0 := by
  ext <;> simp [ePlus, eMinus] <;> norm_num

theorem ePlus_add_eMinus : ePlus + eMinus = 1 := by
  ext <;> simp [ePlus, eMinus] <;> norm_num

/-- Exact two-sheet decoupling in split-complex numbers `𝔸_{+1}`:
every `z = x + j y` splits orthogonally as `(x + y) e₊ + (x - y) e₋`. -/
theorem split_decomp (z : GenComplex 1) :
    z = ⟨z.re + z.im, 0⟩ * ePlus + ⟨z.re - z.im, 0⟩ * eMinus := by
  ext <;> simp [ePlus, eMinus] <;> ring

/-- **Dual Strip-1 Degeneracy Locus `𝓛₁(𝔻) = T𝓛₁` (`dual_numbers_5d.md` Thm. II.1(1)):**
In the dual numbers `𝔸_0 = 𝔻`, `a + b = a * b` holds iff `(a.re, b.re) ∈ 𝓛₁` and
`(a.im, b.im)` lies in the tangent line `(1 - b.re) a.im + (1 - a.re) b.im = 0`. -/
theorem dual_tangent_L1_iff (a b : GenComplex 0) :
    a + b = a * b ↔
      a.re + b.re = a.re * b.re ∧ (1 - b.re) * a.im + (1 - a.re) * b.im = 0 := by
  rw [GenComplex.ext_iff]
  simp only [add_re, add_im, mul_re, mul_im, zero_mul, add_zero]
  constructor
  · rintro ⟨hre, him⟩
    exact ⟨hre, by linarith⟩
  · rintro ⟨hre, htan⟩
    exact ⟨hre, by linarith⟩

end GenComplex

/-! ### Frozen-Real `(2, 2)` Dual Drift (`dual_numbers_5d.md` Thm. II.1(2)) -/

/-- Derivative of the Construction-A (`s = 1`) canonical generator:
`Φ₁'(q, x) = (1 - q) + q / x`. -/
noncomputable def phi1Deriv (q x : ℝ) : ℝ :=
  (1 - q) + q / x

/-- **Frozen-Real `(2, 2)` Dual Drift (`dual_numbers_5d.md` Thm. II.1(2), eq. II.3):**
For every `q ≠ 4 / 3`, while the real part stays frozen at `A_{1, q}(2, 2) = 4`,
the dual drift sweeps via the exact Möbius factor `(4 - 2 q) / (4 - 3 q)`. -/
theorem dual_drift_two_two {q da db : ℝ} (hq : q ≠ 4 / 3) :
    (phi1Deriv q 2 / phi1Deriv q 4) * (da + db) =
      ((4 - 2 * q) / (4 - 3 * q)) * (da + db) := by
  have hden : 4 - 3 * q ≠ 0 := by
    intro h
    apply hq
    linarith
  unfold phi1Deriv
  have h4 : (1 - q) + q / 4 ≠ 0 := by
    intro h
    apply hden
    linarith
  congr 1
  field_simp [hden, h4]
  ring

/-- Endpoint `q = 0`: `(2, 2)` dual drift equals `da + db` (additive tangent). -/
theorem dual_drift_two_two_at_zero (da db : ℝ) :
    (phi1Deriv 0 2 / phi1Deriv 0 4) * (da + db) = da + db := by
  unfold phi1Deriv
  norm_num

/-- Endpoint `q = 1`: `(2, 2)` dual drift equals `2 * (da + db)` (multiplicative tangent). -/
theorem dual_drift_two_two_at_one (da db : ℝ) :
    (phi1Deriv 1 2 / phi1Deriv 1 4) * (da + db) = 2 * (da + db) := by
  unfold phi1Deriv
  norm_num

/-- **General `𝓛₁` Möbius Dual Drift (`dual_numbers_5d.md` Thm. II.1(2), eq. II.2):**
On `𝓛₁` (`a + b = a * b`, where the real part freezes at `u = a * b`), for any `a, b ≠ 0`
and `(1 - q) * (a * b) + q ≠ 0`, the `ε`-channel obeys the exact Möbius law splitting off
the normal component `(b - 1) * da + (a - 1) * db`. -/
theorem dual_drift_L1_mobius {q a b da db : ℝ}
    (ha : a ≠ 0) (hb : b ≠ 0) (hden : (1 - q) * (a * b) + q ≠ 0) :
    (phi1Deriv q a * da + phi1Deriv q b * db) / phi1Deriv q (a * b) =
      (da + db) + q * ((b - 1) * da + (a - 1) * db) / ((1 - q) * (a * b) + q) := by
  have hab : a * b ≠ 0 := mul_ne_zero ha hb
  have h1 : (phi1Deriv q a * da + phi1Deriv q b * db) / phi1Deriv q (a * b) =
      (((1 - q) * (a * b) + q * b) * da + ((1 - q) * (a * b) + q * a) * db) /
        ((1 - q) * (a * b) + q) := by
    unfold phi1Deriv
    have htop : ((1 - q + q / a) * da + (1 - q + q / b) * db) * (a * b) =
        ((1 - q) * (a * b) + q * b) * da + ((1 - q) * (a * b) + q * a) * db := by
      field_simp [ha, hb]
    have hbot : (1 - q + q / (a * b)) * (a * b) = (1 - q) * (a * b) + q := by
      field_simp [hab]
    rw [← htop, ← hbot, mul_div_mul_right _ _ hab]
  rw [h1, ← mul_div_cancel_right₀ (da + db) hden, ← add_div]
  congr 1
  ring

end Hyperops.Groups.TranscendenceModels5D
