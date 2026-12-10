/-
# The identity curve `a = e_q` of the third strip

Informal source: `D:\claudes_corner\notes\opgroups2\identity_curve.md`.

The curve `q*(a) = a/(a - log a)` that appears as (i) the rank-3 window edge, (ii) the collapse
rank of the quotient circle `(X, A_q)/⟨n⟩`, and (iii) the Koenigs branch point, is the curve on
which the base is the identity of `A_q`:

* `Φ_eq_zero_iff`   : `Φ_q a = 0 ↔ q = a/(a - log a)`  (for `a > 0`);
* `e_eq_iff`        : for `q ∈ (0,1)`, `e_q = a ↔ q = a/(a - log a)`;
* `M_const`         : on the curve, `M_q(a,b) = a` for every `b` (the strip-3 map is constant);
* `Φ_pos_iff`       : `0 < Φ_q a ↔ e_q < a` (orientation of `b ↦ M_q(a,b)`);
* `Φ_affine_q`      : `Φ_q a = a + q (log a - a)`, slope `log a - a < 0` (a simple zero in `q`);
* `qstar_mem`, `qstar_ge_one` : `q* ∈ (0,1)` iff `a < 1`;
* `isocline_iff`    : the multiplier isocline `Φ_q L = c · L · Φ_q'(L)` is
                      `log L + α(1-c) L = c`;
* `qminus_iff`      : the parabolic curve `e · Φ_q a = Φ_q e` (i.e. `M_q(a,e) = e`) is
                      `q (a - 1 + 1/e - log a) = a - 1`.
-/
import Hyperops.ConstructionA

namespace Hyperops.Groups.IdentityCurve

open Hyperops

theorem log_lt_self' {a : ℝ} (ha : 0 < a) : Real.log a < a := by
  have := Real.log_le_sub_one_of_pos ha
  linarith

theorem denom_pos {a : ℝ} (ha : 0 < a) : 0 < a - Real.log a := by
  have := log_lt_self' ha
  linarith

/-- `Φ_q a` is affine in `q` with slope `log a - a < 0`. -/
theorem Φ_affine_q (q a : ℝ) : Φ q a = a + q * (Real.log a - a) := by
  simp only [Φ]
  ring

theorem Φ_strictAnti_q {a : ℝ} (ha : 0 < a) : StrictAnti (fun q => Φ q a) := by
  intro q q' h
  simp only [Φ_affine_q]
  have := log_lt_self' ha
  nlinarith

/-- **The curve.** `Φ_q a = 0 ↔ q = a/(a - log a)`. -/
theorem Φ_eq_zero_iff {q a : ℝ} (ha : 0 < a) : Φ q a = 0 ↔ q = a / (a - Real.log a) := by
  have hd := denom_pos ha
  rw [Φ_affine_q]
  constructor
  · intro h
    field_simp
    linarith
  · intro h
    rw [h]
    field_simp
    ring

/-- **Identification.** For `q ∈ (0,1)`: `e_q = a ↔ q = q*(a)`. -/
theorem e_eq_iff {q a : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) :
    e q = a ↔ q = a / (a - Real.log a) := by
  rw [← Φ_eq_zero_iff ha]
  constructor
  · intro h
    rw [← h]
    exact Φ_e hq hq1
  · intro h
    refine Φ_injOn q hq.le hq1.le (Set.mem_Ioi.mpr (e_pos hq hq1)) (Set.mem_Ioi.mpr ha) ?_
    rw [Φ_e hq hq1, h]

/-- On the identity curve the strip-3 map `b ↦ M_q(a,b)` is constant `= a`. -/
theorem M_const {q a : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) (hc : e q = a) (b : ℝ) :
    M q a b = a := by
  refine Φ_injOn q hq.le hq1.le (Set.mem_Ioi.mpr (M_pos hq hq1 ha)) (Set.mem_Ioi.mpr ha) ?_
  rw [Φ_M hq hq1 ha, ← hc, Φ_e hq hq1, mul_zero]

/-- Orientation: `0 < Φ_q a ↔ e_q < a`. -/
theorem Φ_pos_iff {q a : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) :
    0 < Φ q a ↔ e q < a := by
  have hm := Φ_strictMonoOn q hq.le hq1.le
  have he := e_pos hq hq1
  constructor
  · intro h
    by_contra hle0
    have hle : a ≤ e q := not_lt.mp hle0
    rcases eq_or_lt_of_le hle with h' | h'
    · rw [h', Φ_e hq hq1] at h
      exact lt_irrefl _ h
    · have := hm (Set.mem_Ioi.mpr ha) (Set.mem_Ioi.mpr he) h'
      rw [Φ_e hq hq1] at this
      linarith
  · intro h
    have := hm (Set.mem_Ioi.mpr he) (Set.mem_Ioi.mpr ha) h
    rwa [Φ_e hq hq1] at this

theorem qstar_mem {a : ℝ} (ha : 0 < a) (ha1 : a < 1) :
    0 < a / (a - Real.log a) ∧ a / (a - Real.log a) < 1 := by
  have hl : Real.log a < 0 := Real.log_neg ha ha1
  have hd : 0 < a - Real.log a := by linarith
  refine ⟨div_pos ha hd, ?_⟩
  rw [div_lt_one hd]
  linarith

theorem qstar_ge_one {a : ℝ} (ha : 1 ≤ a) : 1 ≤ a / (a - Real.log a) := by
  have ha0 : 0 < a := by linarith
  have hl : 0 ≤ Real.log a := Real.log_nonneg ha
  have hd := denom_pos ha0
  rw [le_div_iff₀ hd]
  linarith

/-- The multiplier isocline `λ = c`, with `λ = Φ_q L/(L Φ_q' L)`, in Lambert form. -/
theorem isocline_iff {q L c : ℝ} (hq : 0 < q) (hL : 0 < L) :
    Φ q L = c * (L * ((1 - q) + q / L)) ↔ Real.log L + α q * (1 - c) * L = c := by
  simp only [Φ, α]
  have hq' : q ≠ 0 := hq.ne'
  have hL' : L ≠ 0 := hL.ne'
  constructor
  · intro h
    field_simp
    field_simp at h
    linarith
  · intro h
    field_simp at h
    field_simp
    linarith

/-- The parabolic curve: `e · Φ_q a = Φ_q e` (equivalently `M_q(a, e) = e`, fixed point `e`)
iff `q (a - 1 + 1/e - log a) = a - 1`. -/
theorem qminus_iff {q a : ℝ} :
    Real.exp 1 * Φ q a = Φ q (Real.exp 1) ↔
      q * (a - 1 + 1 / Real.exp 1 - Real.log a) = a - 1 := by
  simp only [Φ, Real.log_exp]
  have he : Real.exp 1 ≠ 0 := (Real.exp_pos 1).ne'
  constructor
  · intro h
    field_simp
    nlinarith [h]
  · intro h
    field_simp at h
    nlinarith [h]

end Hyperops.Groups.IdentityCurve
