/-
# Boxplus spectral theory: the scalar action

Informal source: `claudes_corner/notes/opgroups/boxplus_spectral.md`.

The limit of `Phi_q^{-1}(w * Phi_q x)` (fixed weight `w >= 0`, `x = exp(u/h)`, `h -> 0`) is the
"leaky ReLU" `star w u = u^+ + w u^-` for `w > 0`, and `0` for `w = 0` (absent entry).
We prove `(R_{>=0}, +, *)` acts on `(R, boxplus)` as a semimodule.
-/
import Mathlib

namespace Hyperops.Groups.Deq

/-- (copied verbatim from `DeqBoxplus.lean` to keep this file self-contained) -/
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

theorem boxplus_idem {u : ℝ} (hu : 0 ≤ u) : boxplus u u = u := by
  unfold boxplus; split_ifs with h
  · simp
  · simp at h; linarith

/-- scalar action: `w > 0` acts as `u^+ + w u^-`, `0` acts as the zero vector. -/
noncomputable def star (w u : ℝ) : ℝ := if w = 0 then 0 else max u 0 + w * min u 0

theorem star_pos {w u : ℝ} (hw : 0 < w) (hu : 0 < u) : star w u = u := by
  unfold star
  simp [hw.ne', hu.le]

theorem star_nonpos {w u : ℝ} (hw : 0 < w) (hu : u ≤ 0) : star w u = w * u := by
  unfold star
  simp [hw.ne', hu]

theorem star_zero (u : ℝ) : star 0 u = 0 := by simp [star]

theorem star_at_zero (a : ℝ) : star a 0 = 0 := by
  unfold star; split_ifs <;> simp

theorem star_one (u : ℝ) : star 1 u = u := by
  rcases lt_or_ge 0 u with h | h
  · exact star_pos one_pos h
  · rw [star_nonpos one_pos h]; ring

theorem star_pos_iff {w u : ℝ} (hw : 0 < w) : 0 < star w u ↔ 0 < u := by
  rcases lt_or_ge 0 u with h | h
  · rw [star_pos hw h]
  · rw [star_nonpos hw h]; constructor
    · intro h'; nlinarith
    · intro h'; linarith

theorem star_mul {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (u : ℝ) :
    star (a * b) u = star a (star b u) := by
  rcases ha.eq_or_lt with rfl | ha
  · simp [star_zero]
  rcases hb.eq_or_lt with rfl | hb
  · simp [star_zero, star_at_zero]
  have hab := mul_pos ha hb
  rcases lt_or_ge 0 u with h | h
  · rw [star_pos hab h, star_pos hb h, star_pos ha h]
  · rw [star_nonpos hab h, star_nonpos hb h, star_nonpos ha (by nlinarith)]; ring

theorem star_boxplus {a : ℝ} (ha : 0 ≤ a) (u v : ℝ) :
    star a (boxplus u v) = boxplus (star a u) (star a v) := by
  rcases ha.eq_or_lt with rfl | ha
  · simp only [star_zero]
    rw [boxplus_of_nonpos (le_refl (0:ℝ)) (le_refl (0:ℝ))]; ring
  rcases le_or_gt u 0 with hu | hu <;> rcases le_or_gt v 0 with hv | hv
  · have h1 : a * u ≤ 0 := by nlinarith
    have h2 : a * v ≤ 0 := by nlinarith
    rw [boxplus_of_nonpos hu hv, star_nonpos ha (by linarith), star_nonpos ha hu,
      star_nonpos ha hv, boxplus_of_nonpos h1 h2]; ring
  · have h2 : 0 < star a v := (star_pos_iff ha).mpr hv
    have h1 : a * u ≤ 0 := by nlinarith
    rw [boxplus_of_pos (Or.inr hv), max_eq_right (by linarith), star_pos ha hv,
      star_nonpos ha hu, boxplus_of_pos (Or.inr hv),
      max_eq_right (by linarith)]
  · have h1 : 0 < star a u := (star_pos_iff ha).mpr hu
    have h2 : a * v ≤ 0 := by nlinarith
    rw [boxplus_of_pos (Or.inl hu), max_eq_left (by linarith), star_pos ha hu,
      star_nonpos ha hv, boxplus_of_pos (Or.inl hu), max_eq_left (by linarith)]
  · have h1 : 0 < star a u := (star_pos_iff ha).mpr hu
    have h2 : 0 < star a v := (star_pos_iff ha).mpr hv
    rw [boxplus_of_pos (Or.inl hu), boxplus_of_pos (Or.inl h1)]
    rcases le_total u v with h | h
    · rw [max_eq_right h, max_eq_right (show star a u ≤ star a v by
        rw [star_pos ha hu, star_pos ha hv]; exact h), star_pos ha hv]
    · rw [max_eq_left h, max_eq_left (show star a v ≤ star a u by
        rw [star_pos ha hu, star_pos ha hv]; exact h), star_pos ha hu]

/-- scalar addition: `(a+b) u = a u ⊞ b u`. -/
theorem star_add {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (u : ℝ) :
    star (a + b) u = boxplus (star a u) (star b u) := by
  rcases ha.eq_or_lt with rfl | ha
  · simp [star_zero, zero_boxplus]
  rcases hb.eq_or_lt with rfl | hb
  · simp [star_zero, zero_boxplus, boxplus_comm]
  have hab := add_pos ha hb
  rcases lt_or_ge 0 u with h | h
  · rw [star_pos hab h, star_pos ha h, star_pos hb h, boxplus_idem h.le]
  · rw [star_nonpos hab h, star_nonpos ha h, star_nonpos hb h,
      boxplus_of_nonpos (by nlinarith) (by nlinarith)]; ring

/-- the action is monotone. -/
theorem star_mono {a : ℝ} (ha : 0 ≤ a) {u v : ℝ} (h : u ≤ v) : star a u ≤ star a v := by
  rcases ha.eq_or_lt with rfl | ha
  · simp [star_zero]
  rcases lt_or_ge 0 u with hu | hu
  · rw [star_pos ha hu, star_pos ha (by linarith)]; exact h
  rcases lt_or_ge 0 v with hv | hv
  · rw [star_nonpos ha hu, star_pos ha hv]; nlinarith
  · rw [star_nonpos ha hu, star_nonpos ha hv]; nlinarith

end Hyperops.Groups.Deq

#print axioms Hyperops.Groups.Deq.star_mul
#print axioms Hyperops.Groups.Deq.star_boxplus
#print axioms Hyperops.Groups.Deq.star_add
#print axioms Hyperops.Groups.Deq.star_mono
