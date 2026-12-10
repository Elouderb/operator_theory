/-
# The Φ_q-calculus: rank drop by the Maurer–Cartan derivative of (0,∞) under A_q

Informal source: `D:\claudes_corner\notes\opgroups2\rank_calculus.md` §1 and §5.

With `Φ q x = (1-q) x + q log x` (Construction A's generator), the Φ_q-derivative of a positive
function `f` is `δ_q f := (Φ_q ∘ f)'`. This file proves, for every real `q`:

* `hasDerivAt_Φ`: `Φ_q' x = (1-q) + q/x` for `x > 0`;
* `hasDerivAt_delta`: the **blend formula** `δ_q f = (1-q) f' + q f'/f`
  (classical derivative at `q = 0`, logarithmic derivative at `q = 1`);
* `delta_hom`: if `Φ_q ∘ h = Φ_q ∘ f + Φ_q ∘ g` (i.e. `h = A_q(f,g)` pointwise) then
  `δ_q h = δ_q f + δ_q g` — the rank `1+q → 1` homomorphism;
* `delta_leibniz`: if `Φ_q ∘ m = g · (Φ_q ∘ f)` (i.e. `m = M_q(f,g)` pointwise) then
  `δ_q m = g' Φ_q(f) + g δ_q f` — the deformed Leibniz rule, which is the product rule at
  `q = 0` and the rule for `(f^g)'/f^g` at `q = 1`;
* `ratio_upper`, `ratio_lower`: for `0 < q, q' < 1` and `x > 0` the ratio of the invariant
  densities `x Φ_q'(x) = (1-q) x + q` is pinched between `min(q/q', (1-q)/(1-q'))` and
  `max(q/q', (1-q)/(1-q'))` times the `q'` one (the interior metrics `d_q` are bi-Lipschitz);
* `Φ_mono_diff`: the integrated form, `Φ_q y - Φ_q x ≤ max(...) (Φ_{q'} y - Φ_{q'} x)` for
  `0 < x ≤ y`.

No `sorry`, no new axioms.
-/
import Mathlib

namespace Hyperops.Groups.RankCalculus

open Real

/-- Construction A's generator `Φ_q(x) = (1-q) x + q log x`. -/
noncomputable def Φ (q x : ℝ) : ℝ := (1 - q) * x + q * Real.log x

@[simp] lemma Φ_zero (x : ℝ) : Φ 0 x = x := by simp [Φ]

@[simp] lemma Φ_one (x : ℝ) : Φ 1 x = Real.log x := by simp [Φ]

lemma hasDerivAt_Φ (q : ℝ) {x : ℝ} (hx : 0 < x) :
    HasDerivAt (Φ q) ((1 - q) + q / x) x := by
  have h1 : HasDerivAt (fun y : ℝ => (1 - q) * y) ((1 - q) * 1) x :=
    (hasDerivAt_id x).const_mul _
  have h2 : HasDerivAt (fun y : ℝ => q * Real.log y) (q * x⁻¹) x :=
    (Real.hasDerivAt_log hx.ne').const_mul q
  have h3 : HasDerivAt (fun y : ℝ => (1 - q) * y + q * Real.log y)
      ((1 - q) * 1 + q * x⁻¹) x := h1.add h2
  rw [mul_one, ← div_eq_mul_inv] at h3
  exact h3

/-- The blend formula: `δ_q f = (1-q) f' + q f'/f`. -/
lemma hasDerivAt_delta (q : ℝ) {f : ℝ → ℝ} {f' x : ℝ} (hf : HasDerivAt f f' x)
    (hpos : 0 < f x) :
    HasDerivAt (fun y => Φ q (f y)) ((1 - q) * f' + q * (f' / f x)) x := by
  have h := (hasDerivAt_Φ q hpos).comp x hf
  have e : (1 - q) * f' + q * (f' / f x) = ((1 - q) + q / f x) * f' := by ring
  rw [e]
  exact h

/-- Rank `1+q → 1`: the Φ_q-derivative turns the pointwise law `A_q` into `+`. -/
lemma delta_hom (q : ℝ) {f g h : ℝ → ℝ} {f' g' x : ℝ}
    (hf : HasDerivAt f f' x) (hg : HasDerivAt g g' x)
    (hfpos : 0 < f x) (hgpos : 0 < g x)
    (hA : (fun y => Φ q (h y)) = fun y => Φ q (f y) + Φ q (g y)) :
    HasDerivAt (fun y => Φ q (h y))
      (((1 - q) * f' + q * (f' / f x)) + ((1 - q) * g' + q * (g' / g x))) x := by
  rw [hA]
  exact (hasDerivAt_delta q hf hfpos).add (hasDerivAt_delta q hg hgpos)

/-- The deformed Leibniz rule for `m = M_q(f,g)`, i.e. `Φ_q ∘ m = g · Φ_q ∘ f`. -/
lemma delta_leibniz (q : ℝ) {f g m : ℝ → ℝ} {f' g' x : ℝ}
    (hf : HasDerivAt f f' x) (hg : HasDerivAt g g' x) (hfpos : 0 < f x)
    (hM : (fun y => Φ q (m y)) = fun y => g y * Φ q (f y)) :
    HasDerivAt (fun y => Φ q (m y))
      (g' * Φ q (f x) + g x * ((1 - q) * f' + q * (f' / f x))) x := by
  rw [hM]
  exact hg.mul (hasDerivAt_delta q hf hfpos)

/-- Endpoint `q = 0` of `delta_leibniz`: the ordinary product rule. -/
lemma leibniz_q0 {f g : ℝ → ℝ} {f' g' x : ℝ} (hf : HasDerivAt f f' x)
    (hg : HasDerivAt g g' x) :
    HasDerivAt (fun y => g y * f y) (g' * f x + g x * f') x := hg.mul hf

/-- Upper pinching of the invariant densities `(1-q) x + q`. -/
lemma ratio_upper {q q' x : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (hq0' : 0 < q') (hq1' : q' < 1)
    (hx : 0 < x) :
    (1 - q) * x + q ≤ max (q / q') ((1 - q) / (1 - q')) * ((1 - q') * x + q') := by
  set Mx := max (q / q') ((1 - q) / (1 - q'))
  have hA : (1 - q) * x ≤ Mx * ((1 - q') * x) := by
    have h1 : (1 - q) / (1 - q') ≤ Mx := le_max_right _ _
    have h2 : 0 ≤ (1 - q') * x := by nlinarith
    have hne : (1 - q') ≠ 0 := by linarith
    have : (1 - q) * x = (1 - q) / (1 - q') * ((1 - q') * x) := by
      rw [← mul_assoc, div_mul_cancel₀ _ hne]
    rw [this]
    exact mul_le_mul_of_nonneg_right h1 h2
  have hB : q ≤ Mx * q' := by
    have h1 : q / q' ≤ Mx := le_max_left _ _
    have : q = q / q' * q' := by field_simp
    calc q = q / q' * q' := this
      _ ≤ Mx * q' := mul_le_mul_of_nonneg_right h1 hq0'.le
  nlinarith

/-- Lower pinching of the invariant densities. -/
lemma ratio_lower {q q' x : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (hq0' : 0 < q') (hq1' : q' < 1)
    (hx : 0 < x) :
    min (q / q') ((1 - q) / (1 - q')) * ((1 - q') * x + q') ≤ (1 - q) * x + q := by
  set mx := min (q / q') ((1 - q) / (1 - q'))
  have hA : mx * ((1 - q') * x) ≤ (1 - q) * x := by
    have h1 : mx ≤ (1 - q) / (1 - q') := min_le_right _ _
    have h2 : 0 ≤ (1 - q') * x := by nlinarith
    have hne : (1 - q') ≠ 0 := by linarith
    have : (1 - q) * x = (1 - q) / (1 - q') * ((1 - q') * x) := by
      rw [← mul_assoc, div_mul_cancel₀ _ hne]
    rw [this]
    exact mul_le_mul_of_nonneg_right h1 h2
  have hB : mx * q' ≤ q := by
    have h1 : mx ≤ q / q' := min_le_left _ _
    have : q = q / q' * q' := by field_simp
    calc mx * q' ≤ q / q' * q' := mul_le_mul_of_nonneg_right h1 hq0'.le
      _ = q := this.symm
  nlinarith

/-- Integrated form: `Φ_q y - Φ_q x ≤ M (Φ_{q'} y - Φ_{q'} x)` for `0 < x ≤ y`, with
`M = max(q/q', (1-q)/(1-q'))`. Hence `d_q ≤ M d_{q'}` for the metrics `d_q = |Φ_q x - Φ_q y|`. -/
lemma Φ_mono_diff {q q' x y : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (hq0' : 0 < q') (hq1' : q' < 1)
    (hx : 0 < x) (hxy : x ≤ y) :
    Φ q y - Φ q x ≤ max (q / q') ((1 - q) / (1 - q')) * (Φ q' y - Φ q' x) := by
  set Mx := max (q / q') ((1 - q) / (1 - q'))
  -- g = M Φ_{q'} - Φ_q is monotone on (0, ∞)
  let g : ℝ → ℝ := fun t => Mx * Φ q' t - Φ q t
  have hderiv : ∀ t ∈ Set.Ioi (0 : ℝ),
      HasDerivAt g (Mx * ((1 - q') + q' / t) - ((1 - q) + q / t)) t := by
    intro t ht
    exact ((hasDerivAt_Φ q' ht).const_mul Mx).sub (hasDerivAt_Φ q ht)
  have hmono : MonotoneOn g (Set.Ioi (0 : ℝ)) := by
    apply monotoneOn_of_deriv_nonneg (convex_Ioi 0)
    · intro t ht
      exact (hderiv t ht).continuousAt.continuousWithinAt
    · intro t ht
      rw [interior_Ioi] at ht
      exact (hderiv t ht).differentiableAt.differentiableWithinAt
    · intro t ht
      rw [interior_Ioi] at ht
      have ht' : (0 : ℝ) < t := ht
      rw [(hderiv t ht).deriv]
      have hr := ratio_upper hq0 hq1 hq0' hq1' ht'
      have key : Mx * ((1 - q') + q' / t) - ((1 - q) + q / t)
          = (Mx * ((1 - q') * t + q') - ((1 - q) * t + q)) / t := by
        field_simp
      rw [key]
      apply div_nonneg _ ht'.le
      linarith
  have := hmono (Set.mem_Ioi.mpr hx) (Set.mem_Ioi.mpr (lt_of_lt_of_le hx hxy)) hxy
  simp only [g] at this
  linarith

end Hyperops.Groups.RankCalculus
