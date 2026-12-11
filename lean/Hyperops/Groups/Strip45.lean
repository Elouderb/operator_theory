/-
# Strips 4→5 and 5→6: generator-free algebra

Informal source: `claudes_corner/notes/opgroups2/strip_4_5_6.md`.

Setting: `U : ℝ → ℝ` is any strip-4→5 solution (pentation-type; height map of the next strip) and
`V : ℝ → ℝ` any strip-5→6 solution, `V (y+1) = U (V y)`, `V 0 = 1`.  Nothing about the generator is used.

* `fold_V`: `V 2 = U a` when `U 1 = a`; at `a = 2` with `U 2 = 4` this is `2[5+q]2 = 4`
  (the fold identities carry the degeneracy one more rank).
* `neg_heights`: `V(-1) = 0`, `V(-2) = -1` from `U 0 = 1`, `U(-1) = 0` and injectivity.
* `rung_six_witness`: `V(-3) = -2` iff `U(-2) = -1`.  On rung 6 (`U` = pentation) `U(-2) = -1`; inside the
  strip `U(-2) = h_min ≠ -1`, so no family analytic in the rank passes through rung 6 (as at rungs 4, 5).
* `bounded_has_fixed_point`: a continuous `U` with `U 0 = 1` that is bounded above has a fixed point
  `h > 0` (the bounded regime `a < a₅` always has a real hexation base point).
* `left_end_of_sign`: the backward orbit criterion: if `U y > y` on `[x, 0]` then `U` has no fixed point
  there (so the left end of the real 5→6 strip is decided by fixed points of `U` below `0`).
* `real_height_iff`: for `μ > 0`, `μ ≠ 1` and real `W, Ψ ≠ 0`, the equation `μ^y Ψ = W` has a real solution
  `y` iff `W/Ψ > 0`.  This is the on-axis / half-offset rule for the singular lattices of Koenigs strips:
  rank 5 (`W₁ < 0 < Ψ₀(1)`) is offset to `Im z = (2k+1)π/ln μ`; rank 6 (same signs) sits on the real axis.
-/
import Mathlib

namespace Hyperops.Groups.Strip45

open Real

/-- `2[5+q]2`: `V 2 = U a` for any strip-5→6 solution, given `U 1 = a`. -/
theorem fold_V (U V : ℝ → ℝ) (a : ℝ) (hrec : ∀ y, V (y + 1) = U (V y)) (h0 : V 0 = 1)
    (hU1 : U 1 = a) : V 2 = U a := by
  have h1 : V 1 = a := by
    have := hrec 0; rw [zero_add, h0, hU1] at this; exact this
  have := hrec 1; rw [show (1 : ℝ) + 1 = 2 by norm_num, h1] at this; exact this

/-- The degeneracy at rank `5+q`: `2[5+q]2 = 4` whenever `2[4+q]2 = 4`. -/
theorem degeneracy_six (U V : ℝ → ℝ) (hrec : ∀ y, V (y + 1) = U (V y)) (h0 : V 0 = 1)
    (hU1 : U 1 = 2) (hU2 : U 2 = 4) : V 2 = 4 := by
  rw [fold_V U V 2 hrec h0 hU1, hU2]

/-- Negative heights of any strip-5→6 solution. -/
theorem neg_heights (U V : ℝ → ℝ) (hU : Function.Injective U) (hrec : ∀ y, V (y + 1) = U (V y))
    (h0 : V 0 = 1) (hU0 : U 0 = 1) (hUm1 : U (-1) = 0) : V (-1) = 0 ∧ V (-2) = -1 := by
  have h1 : V (-1) = 0 := by
    have e : U (V (-1)) = U 0 := by
      have := hrec (-1); rw [show (-1 : ℝ) + 1 = 0 by norm_num, h0] at this
      rw [← this, hU0]
    exact hU e
  refine ⟨h1, ?_⟩
  have e : U (V (-2)) = U (-1) := by
    have := hrec (-2); rw [show (-2 : ℝ) + 1 = -1 by norm_num, h1] at this
    rw [← this, hUm1]
  exact hU e

/-- Rung-6 witness: `V(-3) = -2` iff `U(-2) = -1`. -/
theorem rung_six_witness (U V : ℝ → ℝ) (hU : Function.Injective U)
    (hrec : ∀ y, V (y + 1) = U (V y)) (h0 : V 0 = 1) (hU0 : U 0 = 1) (hUm1 : U (-1) = 0) :
    V (-3) = -2 ↔ U (-2) = -1 := by
  obtain ⟨_, h2⟩ := neg_heights U V hU hrec h0 hU0 hUm1
  have h3 : U (V (-3)) = -1 := by
    have := hrec (-3); rw [show (-3 : ℝ) + 1 = -2 by norm_num, h2] at this; exact this.symm
  constructor
  · intro h; rw [h] at h3; exact h3
  · intro h; rw [← h] at h3; exact hU h3

/-- Bounded regime: a continuous `U` with `U 0 = 1` and `U ≤ B` everywhere has a fixed point `h > 0`. -/
theorem bounded_has_fixed_point (U : ℝ → ℝ) (hc : Continuous U) (h0 : U 0 = 1) (B : ℝ)
    (hB : ∀ y, U y ≤ B) : ∃ h, 0 < h ∧ U h = h := by
  set R := max B 1 + 1 with hR
  have hR0 : (0 : ℝ) ≤ R := by have := le_max_right B 1; linarith
  have hc' : ContinuousOn (fun y => U y - y) (Set.Icc 0 R) := (hc.sub continuous_id).continuousOn
  have hmem : (0 : ℝ) ∈ Set.Icc (U R - R) (U 0 - 0) := by
    constructor
    · have := hB R; have := le_max_left B 1; linarith
    · rw [h0]; norm_num
  obtain ⟨p, hp, hp0⟩ := intermediate_value_Icc' hR0 hc' hmem
  refine ⟨p, ?_, by simp only at hp0; linarith⟩
  rcases eq_or_lt_of_le hp.1 with h | h
  · subst h; simp only [h0] at hp0; norm_num at hp0
  · exact h

/-- If `U y > y` on `[x, 0]`, `U` has no fixed point there. -/
theorem left_end_of_sign (U : ℝ → ℝ) (x : ℝ) (hpos : ∀ y ∈ Set.Icc x 0, y < U y) :
    ∀ y ∈ Set.Icc x 0, U y ≠ y := by
  intro y hy h; have := hpos y hy; rw [h] at this; exact lt_irrefl _ this

/-- On-axis rule: `μ^y Ψ = W` has a real solution iff `W/Ψ > 0` (`μ > 0`, `μ ≠ 1`, `Ψ ≠ 0`). -/
theorem real_height_iff (μ Ψ W : ℝ) (hμ : 0 < μ) (hμ1 : μ ≠ 1) (hΨ : Ψ ≠ 0) :
    (∃ y : ℝ, μ ^ y * Ψ = W) ↔ 0 < W / Ψ := by
  constructor
  · rintro ⟨y, hy⟩
    rw [← hy, mul_div_assoc, div_self hΨ, mul_one]
    exact rpow_pos_of_pos hμ y
  · intro h
    have hlog : Real.log μ ≠ 0 := by
      intro h0
      rcases Real.log_eq_zero.mp h0 with h1 | h1 | h1
      · linarith
      · exact hμ1 h1
      · linarith
    refine ⟨Real.log (W / Ψ) / Real.log μ, ?_⟩
    rw [rpow_def_of_pos hμ, mul_div_cancel₀ _ hlog, exp_log h, div_mul_cancel₀ _ hΨ]

end Hyperops.Groups.Strip45
