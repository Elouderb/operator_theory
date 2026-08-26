/-
# The Lambert `W` function — principal branch on `[0, ∞)`

Mathlib (as pinned here) has no Lambert `W`, so this file builds the branch that the
Construction-A closed forms of `continuous_hyperoperation_framework_checkpoint.md`
§17–§20, §29, §37 actually use: the *principal* branch restricted to `x ≥ 0`.

The construction is elementary.  `wexp y = y·eʸ` is continuous and strictly increasing on
`[0,∞)` with `wexp 0 = 0` and `wexp y ≥ y → ∞`, so by the intermediate value theorem it is
a bijection of `[0,∞)` onto `[0,∞)`; `lambertW` is its inverse, defined by `Classical.choose`
with junk value `0` for negative arguments.

Scope note: this is *only* the `W₀` branch on `[0,∞)`.  The branch `W₋₁`, and `W₀` on
`[-1/e, 0)`, are not constructed here — see `STATUS.md`.
-/
import Mathlib

namespace Hyperops

open Real Set

/-! ### The forward map `y ↦ y eʸ` -/

/-- `wexp y = y · exp y`, the map inverted by Lambert `W`. -/
noncomputable def wexp (y : ℝ) : ℝ := y * Real.exp y

@[simp] theorem wexp_zero : wexp 0 = 0 := by simp [wexp]

theorem wexp_continuous : Continuous wexp := by
  unfold wexp; fun_prop

/-- On `[0,∞)` both factors of `y·eʸ` are nonneg and increasing, one of them strictly. -/
theorem wexp_strictMonoOn : StrictMonoOn wexp (Set.Ici 0) := by
  intro a ha b hb hab
  simp only [Set.mem_Ici] at ha hb
  have hb0 : 0 < b := lt_of_le_of_lt ha hab
  have h1 : a * Real.exp a ≤ b * Real.exp a :=
    mul_le_mul_of_nonneg_right hab.le (Real.exp_pos a).le
  have h2 : b * Real.exp a < b * Real.exp b :=
    mul_lt_mul_of_pos_left (Real.exp_lt_exp.mpr hab) hb0
  simpa [wexp] using lt_of_le_of_lt h1 h2

theorem wexp_injOn : Set.InjOn wexp (Set.Ici 0) := wexp_strictMonoOn.injOn

theorem wexp_nonneg {y : ℝ} (hy : 0 ≤ y) : 0 ≤ wexp y :=
  mul_nonneg hy (Real.exp_pos y).le

/-- `y ≤ y·eʸ` for `y ≥ 0`, since `eʸ ≥ 1`. -/
theorem le_wexp {y : ℝ} (hy : 0 ≤ y) : y ≤ wexp y := by
  have h1 : (1 : ℝ) ≤ Real.exp y := Real.one_le_exp hy
  simp only [wexp]
  nlinarith

theorem wexp_tendsto_atTop : Filter.Tendsto wexp Filter.atTop Filter.atTop := by
  refine Filter.tendsto_atTop_mono' _ ?_ Filter.tendsto_id
  filter_upwards [Filter.eventually_ge_atTop (0 : ℝ)] with y hy using le_wexp hy

/-! ### Existence and uniqueness of the inverse -/

/-- IVT on `[0, x]`: `wexp 0 = 0 ≤ x ≤ x·eˣ = wexp x`. -/
theorem exists_wexp_eq {x : ℝ} (hx : 0 ≤ x) : ∃ y, 0 ≤ y ∧ wexp y = x := by
  have hsub : Set.Icc (wexp 0) (wexp x) ⊆ wexp '' Set.Icc 0 x :=
    intermediate_value_Icc hx wexp_continuous.continuousOn
  have hmem : x ∈ Set.Icc (wexp 0) (wexp x) := by
    rw [wexp_zero]; exact ⟨hx, le_wexp hx⟩
  obtain ⟨y, hy, hyx⟩ := hsub hmem
  exact ⟨y, hy.1, hyx⟩

/-- **The defining property of the principal branch.** -/
theorem exists_unique_wexp {x : ℝ} (hx : 0 ≤ x) : ∃! y, 0 ≤ y ∧ wexp y = x := by
  obtain ⟨y, hy0, hyx⟩ := exists_wexp_eq hx
  refine ⟨y, ⟨hy0, hyx⟩, ?_⟩
  rintro z ⟨hz0, hzx⟩
  exact wexp_injOn (Set.mem_Ici.mpr hz0) (Set.mem_Ici.mpr hy0) (by rw [hzx, hyx])

/-! ### The function -/

/-- The principal branch `W₀` of the Lambert `W` function on `[0,∞)`, with junk value `0`
for negative arguments. -/
noncomputable def lambertW (x : ℝ) : ℝ :=
  if h : 0 ≤ x then Classical.choose (exists_unique_wexp h).exists else 0

theorem lambertW_props {x : ℝ} (hx : 0 ≤ x) : 0 ≤ lambertW x ∧ wexp (lambertW x) = x := by
  have h : lambertW x = Classical.choose (exists_unique_wexp hx).exists := by
    simp only [lambertW, hx, ↓reduceDIte]
  rw [h]
  exact Classical.choose_spec (exists_unique_wexp hx).exists

theorem lambertW_nonneg {x : ℝ} (hx : 0 ≤ x) : 0 ≤ lambertW x := (lambertW_props hx).1

theorem lambertW_wexp {x : ℝ} (hx : 0 ≤ x) : wexp (lambertW x) = x := (lambertW_props hx).2

/-- **W-defining identity:** `W(x)·e^{W(x)} = x` for `x ≥ 0`. -/
theorem lambertW_spec {x : ℝ} (hx : 0 ≤ x) : lambertW x * Real.exp (lambertW x) = x := by
  simpa [wexp] using lambertW_wexp hx

/-- Uniqueness, in the form used to identify closed forms. -/
theorem eq_lambertW {x y : ℝ} (hy : 0 ≤ y) (h : y * Real.exp y = x) : y = lambertW x := by
  have hx : 0 ≤ x := by rw [← h]; exact mul_nonneg hy (Real.exp_pos y).le
  exact (exists_unique_wexp hx).unique ⟨hy, by simpa [wexp] using h⟩
    ⟨lambertW_nonneg hx, lambertW_wexp hx⟩

theorem lambertW_exp_mul {y : ℝ} (hy : 0 ≤ y) : lambertW (y * Real.exp y) = y :=
  (eq_lambertW hy rfl).symm

@[simp] theorem lambertW_zero : lambertW 0 = 0 :=
  (eq_lambertW (le_refl (0 : ℝ)) (by simp)).symm

theorem lambertW_pos {x : ℝ} (hx : 0 < x) : 0 < lambertW x := by
  rcases (lambertW_nonneg hx.le).lt_or_eq with h | h
  · exact h
  · have hs := lambertW_spec hx.le
    rw [← h] at hs
    simp only [Real.exp_zero, zero_mul] at hs
    linarith

theorem lambertW_strictMonoOn : StrictMonoOn lambertW (Set.Ici 0) := by
  intro a ha b hb hab
  simp only [Set.mem_Ici] at ha hb
  rw [← wexp_strictMonoOn.lt_iff_lt (Set.mem_Ici.mpr (lambertW_nonneg ha))
    (Set.mem_Ici.mpr (lambertW_nonneg hb)), lambertW_wexp ha, lambertW_wexp hb]
  exact hab

/-- The omega constant `Ω = W(1) ≈ 0.5671432904…` is positive. -/
theorem lambertW_one_pos : 0 < lambertW 1 := lambertW_pos one_pos

end Hyperops
