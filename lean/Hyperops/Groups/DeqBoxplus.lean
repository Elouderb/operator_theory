/-
# Dequantization track: small formal facts

Informal source: `claudes_corner/notes/opgroups/dequantization_track.md`.

1. `transportRingEquiv`: a ring structure transported along a bijection is isomorphic to the
   original (so spectra, rank, determinants transport).  This is Mathlib's `Equiv.ringEquiv`.
2. `boxplus`: the Maslov dequantization of Construction A at fixed `q ∈ (0,1)`,
   `u ⊞ v = max u v` if `max u v > 0`, else `u + v`.  It is a commutative monoid with unit `0`,
   idempotent on `[0,∞)`, cancellative-additive on `(-∞,0]`, and positive scalings are
   endomorphisms.  It is neither `max` nor `+`.
3. Exponentiation on `ℕ` is right- but not left-distributive over `*`, and not associative,
   so `(×, ^)` is not even a near-semiring.
-/
import Mathlib

namespace Hyperops.Groups.Deq

/-! ### 1. Transport -/

/-- The ring obtained by transporting along `e : X ≃ R` is isomorphic to `R`. -/
def transportRingEquiv {X R : Type*} [Ring R] (e : X ≃ R) :
    letI := e.ring
    X ≃+* R :=
  letI := e.ring
  e.ringEquiv

/-! ### 2. The dequantized Construction-A law -/

/-- `u ⊞ v`: `max` on the positive side, `+` on the non-positive side. -/
noncomputable def boxplus (u v : ℝ) : ℝ := if 0 < max u v then max u v else u + v

theorem boxplus_comm (u v : ℝ) : boxplus u v = boxplus v u := by
  unfold boxplus; rw [max_comm, add_comm]

theorem zero_boxplus (v : ℝ) : boxplus 0 v = v := by
  unfold boxplus
  split_ifs with h
  · rcases le_total v 0 with hv | hv
    · exfalso; simp [max_eq_left hv] at h
    · exact max_eq_right hv
  · have hv : v ≤ 0 := not_lt.mp (fun hv => h (lt_max_of_lt_right hv))
    simp

theorem boxplus_of_pos {u v : ℝ} (h : 0 < u ∨ 0 < v) : boxplus u v = max u v := by
  unfold boxplus; simp only [lt_max_iff.mpr h, ↓reduceIte]

theorem boxplus_of_nonpos {u v : ℝ} (hu : u ≤ 0) (hv : v ≤ 0) : boxplus u v = u + v := by
  unfold boxplus; simp only [not_lt.mpr (max_le hu hv), ↓reduceIte]

theorem boxplus_assoc (u v w : ℝ) :
    boxplus (boxplus u v) w = boxplus u (boxplus v w) := by
  rcases le_or_gt u 0 with hu | hu <;> rcases le_or_gt v 0 with hv | hv <;>
    rcases le_or_gt w 0 with hw | hw
  · rw [boxplus_of_nonpos hu hv, boxplus_of_nonpos hv hw,
      boxplus_of_nonpos (show u + v ≤ 0 by linarith) hw,
      boxplus_of_nonpos hu (show v + w ≤ 0 by linarith), add_assoc]
  · rw [boxplus_of_nonpos hu hv, boxplus_of_pos (Or.inr hw : 0 < u + v ∨ 0 < w),
      max_eq_right (show u + v ≤ w by linarith), boxplus_of_pos (Or.inr hw : 0 < v ∨ 0 < w),
      max_eq_right (show v ≤ w by linarith), boxplus_of_pos (Or.inr hw : 0 < u ∨ 0 < w),
      max_eq_right (show u ≤ w by linarith)]
  · rw [boxplus_of_pos (Or.inr hv : 0 < u ∨ 0 < v), max_eq_right (show u ≤ v by linarith),
      boxplus_of_pos (Or.inl hv : 0 < v ∨ 0 < w), max_eq_left (show w ≤ v by linarith),
      boxplus_of_pos (Or.inr hv : 0 < u ∨ 0 < v), max_eq_right (show u ≤ v by linarith)]
  · rw [boxplus_of_pos (Or.inr hv : 0 < u ∨ 0 < v), max_eq_right (show u ≤ v by linarith),
      boxplus_of_pos (Or.inl hv : 0 < v ∨ 0 < w),
      boxplus_of_pos (Or.inr (lt_max_of_lt_left hv) : 0 < u ∨ 0 < max v w),
      max_eq_right (show u ≤ max v w from hu.trans (le_max_of_le_left hv.le))]
  · rw [boxplus_of_pos (Or.inl hu : 0 < u ∨ 0 < v), max_eq_left (show v ≤ u by linarith),
      boxplus_of_nonpos hv hw, boxplus_of_pos (Or.inl hu : 0 < u ∨ 0 < w),
      max_eq_left (show w ≤ u by linarith), boxplus_of_pos (Or.inl hu : 0 < u ∨ 0 < v + w),
      max_eq_left (show v + w ≤ u by linarith)]
  · rw [boxplus_of_pos (Or.inl hu : 0 < u ∨ 0 < v),
      boxplus_of_pos (Or.inl (lt_max_of_lt_left hu) : 0 < max u v ∨ 0 < w),
      boxplus_of_pos (Or.inr hw : 0 < v ∨ 0 < w),
      boxplus_of_pos (Or.inl hu : 0 < u ∨ 0 < max v w), max_assoc]
  all_goals
    rw [boxplus_of_pos (Or.inl hu : 0 < u ∨ 0 < v),
      boxplus_of_pos (Or.inl (lt_max_of_lt_left hu) : 0 < max u v ∨ 0 < w),
      boxplus_of_pos (Or.inl hv : 0 < v ∨ 0 < w),
      boxplus_of_pos (Or.inl hu : 0 < u ∨ 0 < max v w), max_assoc]

theorem boxplus_idem {u : ℝ} (hu : 0 ≤ u) : boxplus u u = u := by
  unfold boxplus; split_ifs with h
  · simp
  · simp at h; linarith

/-- Positive scalings are endomorphisms of `⊞` (power maps `x ↦ x^c` before the limit). -/
theorem smul_boxplus {c : ℝ} (hc : 0 < c) (u v : ℝ) :
    c * boxplus u v = boxplus (c * u) (c * v) := by
  unfold boxplus
  rw [← mul_max_of_nonneg _ _ hc.le]
  have key : 0 < c * max u v ↔ 0 < max u v :=
    ⟨fun h' => (pos_iff_pos_of_mul_pos h').mp hc, fun h => mul_pos hc h⟩
  simp only [key]
  split_ifs <;> ring

/-- `⊞` is not `max` and not `+`. -/
theorem boxplus_ne_max : boxplus (-1) (-1) ≠ max (-1) (-1) := by
  unfold boxplus; norm_num

theorem boxplus_ne_add : boxplus 1 1 ≠ 1 + 1 := by
  unfold boxplus; norm_num

/-- A negative element absorbed by a positive one: `1 ⊞ (-1) = 1`, so `⊞` is not cancellative. -/
theorem boxplus_absorb : boxplus 1 (-1) = boxplus 1 0 := by
  unfold boxplus; norm_num

/-! ### 3. `(×, ^)` is not a near-semiring -/

theorem pow_right_distrib (a b c : ℕ) : (a * b) ^ c = a ^ c * b ^ c := mul_pow a b c

theorem pow_not_left_distrib : (2 : ℕ) ^ (1 * 1) ≠ 2 ^ 1 * 2 ^ 1 := by decide

theorem pow_not_assoc : ((2 : ℕ) ^ 2) ^ 3 ≠ 2 ^ (2 ^ 3) := by decide

end Hyperops.Groups.Deq

#print axioms Hyperops.Groups.Deq.boxplus_assoc
#print axioms Hyperops.Groups.Deq.smul_boxplus
#print axioms Hyperops.Groups.Deq.zero_boxplus
