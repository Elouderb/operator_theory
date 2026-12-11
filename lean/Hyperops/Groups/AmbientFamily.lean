/-
# The (s,q) surface inside the beta-differential (flat Euclidean triangle) family

Informal source: `claudes_corner/notes/opgroups2/larger_structure.md`.

Extended generator: `Φ'_{s,β,q}(x) = A^(1/s - β)` with `A = (1-q) + q x^(-s)`; `β = 0` is the (s,q) surface.
With `W = q/(q + (1-q) x^s)` and `α = -1/s`:

  `Φ'_{s,β,q}(x) dx = -(q^(1/s) (1-q)^(-β) / s) · W^(α-1) (1-W)^(β-1) dW`,

i.e. `Φ` is the incomplete beta function `B(W; α, β)`, a Schwarz–Christoffel map onto a Euclidean triangle
with angles `(α, β, 1-α-β)π`.  This file proves the algebraic core of that embedding:

1. `W_mul_A`, `oneSub_W_mul_A`: `W·A = q x^(-s)` and `(1-W)·A = 1-q`.
2. `embedding_core`: `W^α (1-W)^β / x = q^α (1-q)^β · A^(1/s-β)` for `α = -1/s`
   (together with `dW/dx = -s W(1-W)/x` this is the differential identity).
3. `endpoint_zero`: at `q = 0` the generator is `Φ' = 1` (the `+` law) for every `β`.
4. `endpoint_one`: at `q = 1`, `Φ' = x^(sβ-1)`.
5. `endpoint_one_is_mul_iff`: the `q = 1` end is `×` (`Φ' = 1/x` on `x > 0`) iff `β = 0`.
   So the framework's two endpoint normalisations cut out exactly the edge `β = 0` (and `α = -1/s`).
-/
import Mathlib

namespace Hyperops.Groups.AmbientFamily

open Real

/-- `A = (1-q) + q x^(-s)`. -/
noncomputable def A (s q x : ℝ) : ℝ := (1 - q) + q * x ^ (-s)

/-- `W = q / (q + (1-q) x^s)`. -/
noncomputable def W (s q x : ℝ) : ℝ := q / (q + (1 - q) * x ^ s)

lemma rpow_neg_mul_rpow {x : ℝ} (hx : 0 < x) (s : ℝ) : x ^ (-s) * x ^ s = 1 := by
  rw [← Real.rpow_add hx]; simp

lemma A_pos {s q x : ℝ} (hx : 0 < x) (hq0 : 0 ≤ q) (hq1 : q < 1) : 0 < A s q x := by
  unfold A
  have := Real.rpow_pos_of_pos hx (-s)
  nlinarith [mul_nonneg hq0 this.le]

lemma den_pos {s q x : ℝ} (hx : 0 < x) (hq0 : 0 ≤ q) (hq1 : q < 1) : 0 < q + (1 - q) * x ^ s := by
  have := Real.rpow_pos_of_pos hx s
  nlinarith [mul_pos (sub_pos.mpr hq1) this]

/-- `A · x^s = q + (1-q) x^s`. -/
lemma A_mul_rpow {s q x : ℝ} (hx : 0 < x) : A s q x * x ^ s = q + (1 - q) * x ^ s := by
  unfold A
  have h := rpow_neg_mul_rpow hx s
  linear_combination q * h

theorem W_mul_A {s q x : ℝ} (hx : 0 < x) (hq0 : 0 ≤ q) (hq1 : q < 1) :
    W s q x * A s q x = q * x ^ (-s) := by
  have hd := den_pos (s := s) hx hq0 hq1
  have hxs := Real.rpow_pos_of_pos hx s
  have key := A_mul_rpow (s := s) (q := q) hx
  have h1 := rpow_neg_mul_rpow hx s
  unfold W
  rw [div_mul_eq_mul_div, div_eq_iff hd.ne']
  -- q * A = q x^(-s) (q + (1-q) x^s)  ⇐  A x^s = q + (1-q)x^s  and  x^(-s) x^s = 1
  have : A s q x = x ^ (-s) * (q + (1 - q) * x ^ s) := by
    rw [← key]; linear_combination (-(A s q x)) * h1
  rw [this]; ring

theorem oneSub_W_mul_A {s q x : ℝ} (hx : 0 < x) (hq0 : 0 ≤ q) (hq1 : q < 1) :
    (1 - W s q x) * A s q x = 1 - q := by
  have h := W_mul_A (s := s) hx hq0 hq1
  have : (1 - W s q x) * A s q x = A s q x - W s q x * A s q x := by ring
  rw [this, h]; unfold A; ring

lemma W_pos {s q x : ℝ} (hx : 0 < x) (hq0 : 0 < q) (hq1 : q < 1) : 0 < W s q x :=
  div_pos hq0 (den_pos hx hq0.le hq1)

lemma oneSub_W_pos {s q x : ℝ} (hx : 0 < x) (hq0 : 0 < q) (hq1 : q < 1) : 0 < 1 - W s q x := by
  have h := oneSub_W_mul_A (s := s) hx hq0.le hq1
  have hA := A_pos (s := s) hx hq0.le hq1
  by_contra hc
  replace hc : 1 - W s q x ≤ 0 := not_lt.mp hc
  nlinarith [mul_nonpos_of_nonpos_of_nonneg hc hA.le]

/-- Algebraic core of the embedding: `W^α (1-W)^β x⁻¹ = q^α (1-q)^β A^(1/s - β)`, `α = -1/s`. -/
theorem embedding_core {s q x β : ℝ} (hs : s ≠ 0) (hx : 0 < x) (hq0 : 0 < q) (hq1 : q < 1) :
    W s q x ^ (-1 / s) * (1 - W s q x) ^ β * x⁻¹
      = q ^ (-1 / s) * (1 - q) ^ β * A s q x ^ (1 / s - β) := by
  have hA := A_pos (s := s) hx hq0.le hq1
  have hW : W s q x = q * x ^ (-s) / A s q x := by
    rw [eq_div_iff hA.ne']; exact W_mul_A hx hq0.le hq1
  have h1W : 1 - W s q x = (1 - q) / A s q x := by
    rw [eq_div_iff hA.ne']; exact oneSub_W_mul_A hx hq0.le hq1
  have hxs : 0 < x ^ (-s) := Real.rpow_pos_of_pos hx _
  have h1q : 0 < 1 - q := sub_pos.mpr hq1
  rw [h1W, hW, Real.div_rpow (mul_pos hq0 hxs).le hA.le, Real.mul_rpow hq0.le hxs.le,
    Real.div_rpow h1q.le hA.le, ← Real.rpow_mul hx.le]
  have e1 : -s * (-1 / s) = 1 := by field_simp
  rw [e1, Real.rpow_one]
  have hsplit : A s q x ^ (1 / s - β) = A s q x ^ (1 / s) / A s q x ^ β := by
    rw [sub_eq_add_neg, Real.rpow_add hA, Real.rpow_neg hA.le]; ring
  have hneg : A s q x ^ (-1 / s) = (A s q x ^ (1 / s))⁻¹ := by
    rw [show (-1 / s) = -(1 / s) by ring, Real.rpow_neg hA.le]
  rw [hsplit, hneg]
  have hAa : 0 < A s q x ^ (1 / s) := Real.rpow_pos_of_pos hA _
  have hAb : 0 < A s q x ^ β := Real.rpow_pos_of_pos hA _
  field_simp

/-- At `q = 0` the extended generator is `Φ' = 1` (the `+` law), for every `s, β`. -/
theorem endpoint_zero (s β x : ℝ) : A s 0 x ^ (1 / s - β) = 1 := by
  unfold A; simp

/-- At `q = 1`, `Φ' = x^(sβ - 1)`. -/
theorem endpoint_one {s β x : ℝ} (hs : s ≠ 0) (hx : 0 < x) :
    A s 1 x ^ (1 / s - β) = x ^ (s * β - 1) := by
  unfold A
  simp only [sub_self, one_mul, zero_add]
  rw [← Real.rpow_mul hx.le]
  congr 1
  field_simp
  ring

/-- The `q = 1` end of the extended family is the `×` generator `Φ' = 1/x` iff `β = 0`. -/
theorem endpoint_one_is_mul_iff {s β : ℝ} (hs : s ≠ 0) :
    (∀ x : ℝ, 0 < x → A s 1 x ^ (1 / s - β) = x⁻¹) ↔ β = 0 := by
  constructor
  · intro h
    have h2 := h 2 two_pos
    rw [endpoint_one hs two_pos, ← Real.rpow_neg_one] at h2
    have hl := congrArg Real.log h2
    rw [Real.log_rpow two_pos, Real.log_rpow two_pos] at hl
    have hlog : Real.log 2 ≠ 0 := by
      have := Real.log_pos (by norm_num : (1 : ℝ) < 2); exact this.ne'
    have : s * β = 0 := by
      have := mul_right_cancel₀ hlog hl
      linarith
    rcases mul_eq_zero.mp this with h' | h'
    · exact absurd h' hs
    · exact h'
  · rintro rfl x hx
    rw [endpoint_one hs hx, mul_zero, zero_sub, Real.rpow_neg_one]

end Hyperops.Groups.AmbientFamily
